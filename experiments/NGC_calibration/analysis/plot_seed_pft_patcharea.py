"""Plot seed member 0001 VEGC per PFT-present patch area by age class.

Use January snapshots from the 2050 branch: each decade and the latest
available year. Ratios are of monthly mean biomass and monthly mean area.
With --latest-only, plot the latest available monthly output instead.
"""

import argparse
import csv
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4
import numpy as np

from plot_ppe_timeseries import hist_dirs
from plot_seed_patch_age import BIOMES, HERE


def latest_monthly_file(site, case_prefix="ngc_seed", suffix=""):
    case = f"{site}_{case_prefix}_ninst{suffix}"
    files = {}
    pattern = re.compile(re.escape(case) + r"\.clm2_0001\.h0a\.(\d{4})-(\d{2})\.nc$")
    for directory in hist_dirs(case):
        if not os.path.isdir(directory):
            continue
        with os.scandir(directory) as entries:
            for entry in entries:
                match = pattern.fullmatch(entry.name)
                if match and entry.is_file():
                    year, month = int(match[1]), int(match[2])
                    if not 1 <= month <= 12:
                        raise ValueError(f"{entry.path}: invalid month")
                    if year >= 2050:
                        files.setdefault((year, month), entry.path)
    if not files:
        return None
    date = max(files)
    return date, files[date]


def snapshots(site, latest_only=False):
    case = f"{site}_ngc_seed_ninst"
    files = {}
    if latest_only:
        latest = latest_monthly_file(site)
        if latest:
            date, path = latest
            files[date] = path
    else:
        for year in range(2050, 2100):
            name = f"{case}.clm2_0001.h0a.{year}-01.nc"
            path = next((os.path.join(d, name) for d in hist_dirs(case)
                         if os.path.isfile(os.path.join(d, name))), None)
            if path:
                files[(year, 1)] = path
    if not files:
        return {}
    dates = ([max(files)] if latest_only else
             sorted({date for date in files if date[0] % 10 == 0} | {max(files)}))
    result = {}
    for year, month in dates:
        path = files[(year, month)]
        before = os.stat(path)
        with netCDF4.Dataset(path) as ds:
            ages = np.asarray(ds["fates_levage"][:], dtype=float)
            pft_map = np.asarray(ds["fates_pftmap_levagepft"][:], dtype=int)
            age_map = np.asarray(ds["fates_agmap_levagepft"][:], dtype=int) - 1
            biomass = np.ma.filled(ds["FATES_VEGC_APPF"][0, :, 0], np.nan)
            area = np.ma.filled(ds["FATES_PATCHAREA_APPF"][0, :, 0], np.nan)
            if (not np.all(np.isfinite(biomass)) or not np.all(np.isfinite(area))
                    or np.any(area < 0) or np.any(pft_map < 1)
                    or np.any(age_map < 0) or np.any(age_map >= len(ages))):
                raise ValueError(f"{path}: invalid APPF values or maps")
            if np.any((area == 0) & (biomass > 1e-8)):
                raise ValueError(f"{path}: biomass present with zero PFT patch area")
            data = {}
            fractions = {}
            for pft in np.unique(pft_map):
                mask = pft_map == pft
                indices = age_map[mask]
                if len(np.unique(indices)) != len(indices):
                    raise ValueError(f"{path}: duplicate age indices for PFT {pft}")
                density = np.full(len(ages), np.nan)
                area_pft = area[mask]
                density[indices] = np.divide(
                    biomass[mask], area_pft,
                    out=np.full(area_pft.shape, np.nan, dtype=float), where=area_pft > 0
                )
                if np.any(area_pft > 0):
                    data[pft] = density
                    fractions[pft] = float(area_pft.sum())
        after = os.stat(path)
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise RuntimeError(f"{path}: file changed while reading; retry")
        label = f"{year:04d}-{month:02d}" if latest_only else f"January {year}"
        result[label] = (ages, data, fractions)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--latest-only", action="store_true",
                        help="Plot only the latest available month at each site")
    args = parser.parse_args()
    with open(os.path.join(HERE, "..", "sites_regrowth.csv"), newline="") as fh:
        sites = {row["site"]: (float(row["lat"]), float(row["lon"]))
                 for row in csv.DictReader(fh, skipinitialspace=True)}
    outdir = os.path.join(HERE, "figures")
    os.makedirs(outdir, exist_ok=True)
    for site in [name for names in BIOMES.values() for name in names]:
        data = snapshots(site, latest_only=args.latest_only)
        if not data:
            print(f"{site}: no second-segment {'monthly' if args.latest_only else 'January'} output",
                  flush=True)
            continue
        pfts = sorted({pft for _, values, _ in data.values() for pft in values})
        if not pfts:
            raise ValueError(f"{site}: no PFT-present patch areas in selected snapshots")
        ncols = min(3, len(pfts))
        nrows = (len(pfts) + ncols - 1) // ncols
        fig = plt.figure(figsize=(4.5 * ncols, 3.3 * nrows + 3))
        grid = fig.add_gridspec(nrows + 1, ncols)
        axes = [fig.add_subplot(grid[i // ncols, i % ncols]) for i in range(len(pfts))]
        area_ax = fig.add_subplot(grid[nrows, :])
        colors = plt.colormaps["viridis"](np.linspace(0.15, 0.9, len(data)))
        for ax, pft in zip(axes, pfts):
            for color, (label, (ages, values, _)) in zip(colors, data.items()):
                if pft in values:
                    ax.plot(ages, values[pft], color=color, marker=".", label=label)
            ax.set_title(f"PFT {pft}")
            ax.set_xlabel("Patch age class lower bound (years)")
            ax.set_ylabel("VEGC (kg C m$^{-2}$ PFT-present patch)")
            ax.set_ylim(bottom=0)
            ax.grid(alpha=0.25)
        width = 0.8 / len(data)
        positions = np.arange(len(pfts))
        for i, (color, (_, (_, _, fractions))) in enumerate(zip(colors, data.items())):
            area_ax.bar(positions + (i - (len(data) - 1) / 2) * width,
                        [fractions.get(pft, 0) for pft in pfts], width=width, color=color)
        area_ax.set_xticks(positions, [f"PFT {pft}" for pft in pfts])
        area_ax.set_ylabel("Fraction of site area")
        area_ax.set_title("Area of patches containing each PFT (fractions may overlap)")
        area_ax.set_ylim(bottom=0)
        area_ax.grid(axis="y", alpha=0.25)
        handles = [plt.Line2D([], [], color=color, marker=".", label=label)
                   for color, label in zip(colors, data)]
        fig.legend(handles=handles, loc="lower center", ncol=min(len(handles), 4))
        lat, lon = sites[site]
        fig.suptitle(f"{site} ({lat:.2f}°, {lon:.2f}°) — seed PPE instance 0001\n"
                     "PFT biomass divided by PFT-present patch area")
        fig.tight_layout(rect=(0, 0.08, 1, 0.91))
        suffix = "_latest" if args.latest_only else ""
        path = os.path.join(outdir, f"seed_vegc_pft_patcharea_{site}_0001{suffix}.png")
        fig.savefig(path, dpi=150)
        plt.close(fig)
        print(f"{site}: {list(data)}, PFTs {pfts} -> {path}", flush=True)


if __name__ == "__main__":
    main()
