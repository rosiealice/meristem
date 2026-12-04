#!/usr/bin/env python
"""Subset CRUJRA DATM forcing (plus domain and user_mods) for points listed in a CSV.

Uses CTSM's `subset_data point` for everything (domain file, user_mods, DATM
stream lines, output file format), but replaces its slow per-site DATM
extraction. The CRUJRA files are uncompressed NetCDF-3 laid out (time, lat, lon),
so a point read is a strided read that makes the filesystem read most of the
file (7 GB/year for TPQWL) once per site. Instead:

  1. Stage 1 reads each input file ONCE, in large sequential time slabs, and
     pulls out the points for ALL sites. Files are processed in parallel
     (--jobs) and the point series are cached as small .npz files.
  2. Stage 2 runs `subset_data point` per site; its DATM extraction is patched
     to take the values from the cache, so the output files are built by the
     same CTSM code path (same variables, attributes, dtype, file format).

CSV columns: site, lat, lon  (years come from --datm-syr / --datm-eyr)
Example:
    site,lat,lon
    Hyytiala,61.85,24.29
"""

import argparse
import configparser
import csv
import hashlib
import logging
import multiprocessing
import os
import pickle
import shutil
import sys
import time
from pathlib import Path

import numpy as np

CTSM_ROOT = "/cluster/work/users/rosief/noresm3_0_beta31a/components/clm"
INPUTDATA = "/cluster/shared/noresm/inputdata"
DEFAULT_CFG = "tools/site_and_regional/default_data_2000.cfg"
SLAB_STEPS = 146  # time steps read at once (1460 steps/yr -> 10 slabs)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("csv_file", help="CSV with site, lat, lon columns")
    p.add_argument("--outdir", required=True, help="Top-level output directory (one subdir per site)")
    p.add_argument("--ctsm-root", default=CTSM_ROOT)
    p.add_argument("--inputdata-dir", default=INPUTDATA)
    p.add_argument("--cfg-file", default=None, help="Optional subset_data cfg file (default: CTSM default)")
    p.add_argument("--datm-syr", type=int, default=1901, help="Default start year")
    p.add_argument("--datm-eyr", type=int, default=2014, help="Default end year")
    p.add_argument("--create-surface", action="store_true", help="Also subset surface data")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--jobs", type=int, default=8, help="Input files read in parallel in stage 1")
    p.add_argument("--cache-dir", default=None, help="Point cache (default: <outdir>/.point_cache)")
    p.add_argument("--dry-run", action="store_true", help="Print commands without running them")
    return p.parse_args()


def read_sites(path):
    with open(path, newline="") as f:
        rows = [r for r in csv.DictReader(f) if r and not (r.get("site") or "").startswith("#")]
    for r in rows:
        missing = [c for c in ("site", "lat", "lon") if not r.get(c)]
        if missing:
            sys.exit(f"Row {r} is missing columns: {missing}")
    return rows


def site_years(args, row):
    return range(args.datm_syr, args.datm_eyr + 1)


def lon_type(lon):
    return 360 if lon > 180 else 180


def build_command(args, row):
    outdir = Path(args.outdir) / row["site"]
    years = site_years(args, row)
    cmd = [
        "point",
        "--lat", str(float(row["lat"])),
        "--lon", str(float(row["lon"])),
        "--site", row["site"],
        "--create-datm", "--create-domain", "--create-user-mods",
        "--datm-syr", str(years[0]),
        "--datm-eyr", str(years[-1]),
        "--inputdata-dir", args.inputdata_dir,
        "--outdir", str(outdir),
        # Lons in [0, 180] are ambiguous to subset_data, so always state the convention
        "--lon-type", str(lon_type(float(row["lon"]))),
    ]
    if args.create_surface:
        # Betzy only has the 78-pft surface file, which subset_data selects with --crop
        cmd += ["--create-surface", "--crop"]
    if args.cfg_file:
        cmd += ["--cfg-file", args.cfg_file]
    if args.overwrite:
        cmd.append("--overwrite")
    return cmd


# ---------------------------------------------------------------- stage 1

def input_files(args, rows):
    """Map input file -> list of site rows needing it (same paths subset_data builds)."""
    cfg = configparser.ConfigParser()
    cfg.read(args.cfg_file or Path(args.ctsm_root) / DEFAULT_CFG)
    indir = Path(args.inputdata_dir) / cfg.get("datm", "dir")
    streams = [("solardir", "solartag"), ("precdir", "prectag"), ("tpqwdir", "tpqwtag")]
    files = {}
    for row in rows:
        for year in site_years(args, row):
            for dir_key, tag_key in streams:
                path = indir / cfg.get("datm", dir_key) / f"{cfg.get('datm', tag_key)}{year}.nc"
                files.setdefault(str(path), []).append(row)
    return files


def cache_file(cache_dir, file_in):
    # subset_data builds paths containing "/./", so normalise before hashing
    return Path(cache_dir) / (hashlib.sha1(os.path.normpath(file_in).encode()).hexdigest() + ".pkl")


def build_cache(task):
    """Read one input file once; store, per site, the point dataset subset_data would build.

    The stored datasets are fully loaded and still carry the original attributes
    and encoding, so stage 2 never has to touch the (slow to open) big input file.
    """
    import xarray as xr  # pylint: disable=import-outside-toplevel

    file_in, rows, cache_dir, ctsm_root = task
    out = cache_file(cache_dir, file_in)
    if out.exists():
        return file_in, "cached", 0.0
    t_start = time.time()
    print(f"  {stamp()} started : {Path(file_in).name}", flush=True)
    sys.path.insert(1, str(Path(ctsm_root) / "python"))
    from ctsm.longitude import Longitude, detect_lon_type  # pylint: disable=import-outside-toplevel

    with xr.open_dataset(file_in) as ds:
        # same 1-d coordinates as BaseCase.create_1d_coord
        lon0 = np.asarray(ds["LONGXY"][0, :])
        lat0 = np.asarray(ds["LATIXY"][:, 0])
        f_in = ds.assign(
            {
                "lon": xr.DataArray(lon0, name="lon", dims="lon", coords={"lon": lon0}),
                "lat": xr.DataArray(lat0, name="lat", dims="lat", coords={"lat": lat0}),
            }
        )
        ftype = detect_lon_type(f_in["lon"])
        points = {}
        index = {}
        for row in rows:
            plon = Longitude(float(row["lon"]), lon_type(float(row["lon"]))).get(ftype)
            point = f_in.sel(lon=plon, lat=float(row["lat"]), method="nearest")
            points[row["site"]] = point
            index[row["site"]] = (
                int(f_in.get_index("lat").get_loc(float(point["lat"]))),
                int(f_in.get_index("lon").get_loc(float(point["lon"]))),
            )
        ntime = ds.sizes["time"]
        for var in ds.data_vars:
            if ds[var].dims != ("time", "lat", "lon"):
                continue
            series = {site: np.empty(ntime, dtype=ds[var].dtype) for site in index}
            for t0 in range(0, ntime, SLAB_STEPS):
                slab = ds[var].isel(time=slice(t0, t0 + SLAB_STEPS)).values
                for site, (j, i) in index.items():
                    series[site][t0 : t0 + SLAB_STEPS] = slab[:, j, i]
            for site, arr in series.items():
                points[site][var] = points[site][var].copy(data=arr)
        for point in points.values():
            point.load()
    tmp = out.with_suffix(".tmp")
    with open(tmp, "wb") as f:
        pickle.dump(points, f)
    tmp.rename(out)
    return file_in, "done", time.time() - t_start


# ---------------------------------------------------------------- stage 2

def stamp():
    return time.strftime("%H:%M:%S")


def patch_subset_data(args):
    """Import subset_data and patch the pieces that don't fit this setup; returns the module."""
    sys.path.insert(1, str(Path(args.ctsm_root) / "python"))
    from ctsm import subset_data  # pylint: disable=import-outside-toplevel
    from ctsm.site_and_regional.single_point_case import SinglePointCase  # pylint: disable=import-outside-toplevel

    cache_dir = args.cache_dir or str(Path(args.outdir) / ".point_cache")
    # In NorESM, cdeps lives at <noresm>/components/cdeps, not under the CTSM
    # root, so the stock setup_user_mods cannot find user_nl_datm_streams.
    cdeps_nl = Path(args.ctsm_root).parent / "cdeps/datm/cime_config/user_nl_datm_streams"

    def setup_user_mods(user_mods_dir, cesmroot):
        Path(user_mods_dir).mkdir(exist_ok=True)
        shutil.copyfile(Path(cesmroot) / "cime_config/user_nl_clm", Path(user_mods_dir) / "user_nl_clm")
        shutil.copyfile(cdeps_nl, Path(user_mods_dir) / "user_nl_datm_streams")

    orig_extract = SinglePointCase.extract_datm_at

    def extract_datm_at(self, file_in, file_out):
        """Same steps as the CTSM method, but with values taken from the point cache."""
        cache = cache_file(cache_dir, str(file_in))
        if not cache.exists():
            return orig_extract(self, file_in, file_out)
        with open(cache, "rb") as f:
            points = pickle.load(f)
        if self.tag not in points:
            return orig_extract(self, file_in, file_out)
        f_out = points[self.tag]
        f_out = f_out.expand_dims(["lat", "lon"])
        f_out = f_out.transpose("time", "lat", "lon")
        self.update_metadata(f_out)
        f_out.attrs["Created_from"] = file_in
        self.write_to_netcdf(f_out, file_out)
        f_out.close()

    subset_data.setup_user_mods = setup_user_mods
    SinglePointCase.extract_datm_at = extract_datm_at
    return subset_data


def run_subset_data(subset_data, cmd):
    """Run subset_data in-process; returns its exit code."""
    # Harmless: we keep all PFTs, so "no dominant pft" is expected
    logging.getLogger("ctsm.site_and_regional.single_point_case").addFilter(
        lambda rec: "No dominant pft" not in rec.getMessage()
    )
    old_argv = sys.argv
    sys.argv = ["subset_data"] + cmd
    try:
        subset_data.main()
        return 0
    except SystemExit as err:
        if isinstance(err.code, str):
            print(f"ERROR: {err.code}", file=sys.stderr)
        return err.code if isinstance(err.code, int) else 1
    except Exception as err:  # pylint: disable=broad-except
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    finally:
        sys.argv = old_argv


def drop_mpi_serial(path):
    """Betzy defines no modules for mpi-serial, so case.setup fails; keep the default mpilib."""
    if not os.path.exists(path):
        return
    with open(path) as f:
        lines = f.readlines()
    with open(path, "w") as f:
        f.writelines(l for l in lines if "MPILIB=mpi-serial" not in l)


def main():
    args = parse_args()
    rows = read_sites(args.csv_file)
    if args.dry_run:
        for row in rows:
            print(f"subset_data {' '.join(build_command(args, row))}")
        return

    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    cache_dir = args.cache_dir or str(Path(args.outdir) / ".point_cache")
    Path(cache_dir).mkdir(parents=True, exist_ok=True)

    files = input_files(args, rows)
    print(f"Stage 1: reading {len(files)} input files for {len(rows)} sites with {args.jobs} workers", flush=True)
    tasks = [(f, r, cache_dir, args.ctsm_root) for f, r in files.items()]
    t0 = time.time()
    with multiprocessing.Pool(min(args.jobs, len(tasks))) as pool:
        results = pool.imap_unordered(build_cache, tasks)
        for n in range(1, len(tasks) + 1):
            while True:
                try:
                    name, status, secs = results.next(timeout=60)
                    break
                except multiprocessing.TimeoutError:
                    print(f"  {stamp()} still working... {n - 1}/{len(tasks)} files done, "
                          f"{(time.time() - t0) / 60:.1f} min elapsed", flush=True)
            elapsed = time.time() - t0
            eta = elapsed / n * (len(tasks) - n)
            print(f"  {stamp()} [{n}/{len(tasks)}] {status} ({secs:.0f}s): {Path(name).name}"
                  f" | elapsed {elapsed / 60:.1f} min, ETA ~{eta / 60:.1f} min", flush=True)
    print(f"Stage 1 finished in {(time.time() - t0) / 60:.1f} min", flush=True)

    print("Stage 2: running subset_data per site", flush=True)
    subset_data = patch_subset_data(args)
    failed = []
    for k, row in enumerate(rows, 1):
        cmd = build_command(args, row)
        print(f"\n=== {stamp()} site {k}/{len(rows)}: {row['site']} ===\nsubset_data {' '.join(cmd)}", flush=True)
        site_dir = Path(args.outdir) / row["site"]
        if args.create_surface:
            # unlink rather than overwrite in place: a running case may still hold the old file open
            for f in site_dir.glob("surfdata_*.nc"):
                f.unlink()
        if run_subset_data(subset_data, cmd) != 0:
            failed.append(row["site"])
        elif args.create_surface and not any(f.stat().st_size > 0 for f in site_dir.glob("surfdata_*.nc")):
            print(f"ERROR: surface file for {row['site']} is missing or empty", file=sys.stderr)
            failed.append(row["site"])
        else:
            drop_mpi_serial(os.path.join(args.outdir, row["site"], "user_mods", "shell_commands"))
    if failed:
        sys.exit(f"Failed sites: {', '.join(failed)}")


if __name__ == "__main__":
    main()
