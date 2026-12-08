"""Compare baseline FATES_VEGC with Xu et al. 1-degree Chapman-Richards biomass recovery curves.

Curve: AGB(t) = agbmax * (1 - exp(-b t))^c + d   [Mg ha-1], from the Xu et al. code
(codepath/main/curvefit/fit/curvefitting_hum_CI.py, funtype 12).
Curve values are converted to kgC m-2 with CARBON_FRACTION (0.5) and 1 Mg ha-1 = 0.1 kg m-2.

Model: annual mean FATES_VEGC of the baseline members, with age = year - restart year, since
the runs start from a 2100 state and the curve is an age-since-disturbance curve. This is a
rough comparison only: the model's stand is not bare ground, and the Xu curves are tropical.

Usage: python compare_xu_recovery.py [--sites ...] [--start-year 2100]
"""

import argparse
import csv
import os
import re
import sys
import time
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from plot_ppe_timeseries import find_members, read_member  # noqa: E402

ZARR = "https://s3.gfz.de/dog.atlaseo-glm.eo-gridded-data/collections/XU_RECOVERY_CURVES/XU_RECOVERY_CURVES_v1.0.zarr"
SITES_CSV = os.path.join(HERE, "..", "sites.csv")
CARBON_FRACTION = 0.47  # dry biomass to carbon, as in O'Sullivan et al. (2024) and fit_global_regrowth.py
MG_HA_TO_KGC_M2 = 0.1 * CARBON_FRACTION
AGE_ORIGIN = 2000  # model age 0 = year 2000
TAPE = "h0a"
VAR = "FATES_VEGC"
AGES = np.arange(0, 151)
BINNED_DIR = "/cluster/work/users/rosief/regrowth_fit"
CACHE_DIR = "/cluster/work/users/rosief/regrowth_cache"


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def load_sites():
    with open(SITES_CSV) as fh:
        return {r["site"]: (float(r["lat"]), float(r["lon"])) for r in csv.DictReader(fh)}


def curve_params(ds, lat, lon):
    """Nearest 1-degree cell parameters for every disturbance type; NaN where no data."""
    # One remote read for the whole cell; per-value access on the lazy store is slow.
    cell = ds[["agbmax", "b", "c", "d"]].sel(latitude=lat, longitude=lon, method="nearest").load()
    log(f"  nearest cell lat={float(cell.latitude):.2f} lon={float(cell.longitude):.2f}")
    return {str(t): {v: float(cell[v].sel(disturbance_type=t)) for v in ["agbmax", "b", "c", "d"]}
            for t in cell.disturbance_type.values}


def chapman_richards(p, age):
    """Curve in kgC m-2 at the given ages (years)."""
    agb = p["agbmax"] * (1.0 - np.exp(-p["b"] * age)) ** p["c"] + p["d"]
    return agb * MG_HA_TO_KGC_M2


def model_annual_vegc(site, suffix, start_year, end_year, refresh=False):
    """Return {member: (ages, annual mean VEGC)} with age = year - start_year.

    Results are cached per site/suffix/period in CACHE_DIR so the monthly files are read once.
    """
    cache = os.path.join(CACHE_DIR, f"model_vegc_{site}{suffix}_{start_year}_{end_year}.npz")
    if os.path.exists(cache) and not refresh:
        log(f"  {site}: loading cached series {cache}")
        z = np.load(cache)
        return {str(m): (z[f"{i}_years"] - AGE_ORIGIN, z[f"{i}_vals"]) for i, m in enumerate(z["members"])}

    members = find_members(site, TAPE, (start_year, end_year), suffix=suffix)
    # One January file per year: each file is a monthly mean, so this is a yearly VEGC snapshot.
    members = {m: [f for f in fs if re.search(r"\.\d{4}-01(-\d{5})?\.nc$", f)] for m, fs in members.items()}
    log(f"  {site}: {len(members)} members, {sum(len(f) for f in members.values())} January files")
    out = {}
    for m, files in members.items():
        t0 = time.time()
        x, data = read_member(files)
        log(f"  {site} member {m}: read {len(files)} files in {time.time() - t0:.1f} s")
        if VAR not in data:
            continue
        vals = data[VAR][0]
        years = np.floor(x).astype(int)
        ages, means = [], []
        for y in np.unique(years):
            ages.append(y)
            means.append(vals[years == y].mean())
        out[m] = (np.array(ages), np.array(means))

    if out:
        os.makedirs(CACHE_DIR, exist_ok=True)
        arrays = {"members": np.array(list(out))}
        for i, (ages, vals) in enumerate(out.values()):
            arrays[f"{i}_years"], arrays[f"{i}_vals"] = ages, vals
        np.savez(cache, **arrays)
        log(f"  {site}: cached series to {cache}")
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sites", nargs="+", default=None)
    p.add_argument("--suffix", default="", help="Variant case suffix, e.g. _co2x2_cont")
    p.add_argument("--binned-dir", default=BINNED_DIR, help="Folder with regrowth_binned_<site>.csv from fit_global_regrowth.py")
    p.add_argument("--start-year", type=int, default=2000)
    p.add_argument("--end-year", type=int, default=2249)
    p.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    p.add_argument("--refresh", action="store_true", help="Ignore cached model series and re-read the output")
    args = p.parse_args()

    sites = load_sites()
    names = args.sites or list(sites)
    log(f"Opening Xu Zarr store: {ZARR}")
    ds = xr.open_zarr(ZARR, consolidated=None)
    log("Store opened")
    os.makedirs(args.outdir, exist_ok=True)

    fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharey=False)
    for ax, site in zip(axes.flat, names):
        log(f"Site {site}")
        lat, lon = sites[site]
        params = curve_params(ds, lat, lon)
        model = model_annual_vegc(site, args.suffix, args.start_year, args.end_year, refresh=args.refresh)
        if not model:
            print(f"{site}: no {TAPE} {VAR} found, skipping")
            ax.set_title(f"{site}: no model output")
            continue

        print(f"\n{site} ({lat:.2f}N, {lon:.2f}E), model members: {len(model)}")
        for t, pr in params.items():
            if np.isnan(pr["agbmax"]):
                print(f"  {t}: no data at this cell")
                continue
            c = chapman_richards(pr, AGES)
            ax.plot(AGES, c, label=f"Xu {t}")
            print(f"  {t}: curve at age 50 = {chapman_richards(pr, np.array([50.0]))[0]:.2f}, "
                  f"100 = {chapman_richards(pr, np.array([100.0]))[0]:.2f} kgC m-2")

        binned_path = os.path.join(args.binned_dir, f"regrowth_binned_{site}.csv")
        if os.path.exists(binned_path):
            b = pd.read_csv(binned_path)
            med = b["median"] * MG_HA_TO_KGC_M2
            lo = med - b["q25"] * MG_HA_TO_KGC_M2
            hi = b["q75"] * MG_HA_TO_KGC_M2 - med
            ax.errorbar(b["age_bin"], med, yerr=[lo, hi], fmt="o", ms=2.5, color="k", ecolor="0.5",
                        elinewidth=0.6, capsize=0, zorder=3, label="GAMI-CCI median, 25-75% (site window)")
            log(f"  {site}: {len(b)} GAMI-CCI bins, ages {b['age_bin'].min()}-{b['age_bin'].max()}")
        else:
            log(f"  {site}: no binned GAMI-CCI data at {binned_path}")

        allv = np.concatenate([v for _, v in model.values()])
        for m, (ages, vals) in model.items():
            ax.plot(ages, vals, color="0.6", lw=0.8)
        ax.plot([], [], color="0.6", label="model members")
        print(f"  model VEGC: min {allv.min():.2f}, max {allv.max():.2f} kgC m-2")

        ax.set_title(site)
        ax.set_xlabel("year since 2000 (age)")
        ax.set_ylabel("VEGC / AGB (kgC m-2)")
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3)

    for ax in list(axes.flat)[len(names):]:
        ax.axis("off")
    fig.suptitle("Baseline FATES_VEGC vs Xu et al. recovery curves (Chapman-Richards, nearest 1 deg cell)")
    fig.tight_layout()
    out = os.path.join(args.outdir, f"compare_xu_recovery{args.suffix}.png")
    fig.savefig(out, dpi=150)
    print(f"\nsaved {out} ({os.path.getsize(out) / 1e3:.0f} kB)")


if __name__ == "__main__":
    main()
