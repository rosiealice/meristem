"""Plot top-layer crown area per patch area from mortality APPF restarts."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import netCDF4
import numpy as np

from plot_mortality_restart_pft import PFT_COLORS, RUNROOT
from plot_seed_patch_age import HERE
from plot_seed_pft_patcharea import latest_monthly_file


def read_canopy(site):
    latest = latest_monthly_file(site, "ngc_lh", "_appf")
    if latest is None:
        raise FileNotFoundError(f"{site}: no mortality APPF history file")
    (year, month), _ = latest
    year, month = (year + 1, 1) if month == 12 else (year, month + 1)
    date = f"{year:04d}-{month:02d}-01"
    case = f"{site}_ngc_lh_ninst_appf"
    path = RUNROOT / case / "run" / f"{case}.clm2_0001.r.{date}-00000.nc"
    before = path.stat()
    with netCDF4.Dataset(path) as ds:
        counts = np.ma.filled(ds["fates_CohortsPerPatch"][:], -1)
        positions = np.flatnonzero(counts >= 0)
        if len(positions) != int(ds["fates_PatchesPerSite"][0]):
            raise ValueError(f"{path}: inconsistent patch count")
        age = np.ma.filled(ds["fates_age"][:], np.nan)
        area = np.ma.filled(ds["fates_area"][:], np.nan)
        pft = np.ma.filled(ds["fates_pft"][:], -1)
        layers = np.ma.filled(ds["fates_canopy_layer"][:], -1)
        crown = np.ma.filled(ds["fates_cohort_area"][:], np.nan)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise RuntimeError(f"{path}: restart changed during read")
    patches = []
    for pos in positions:
        count = int(counts[pos])
        if (not np.isfinite(age[pos]) or age[pos] < 0 or not np.isfinite(area[pos])
                or area[pos] <= 0 or pos + count > len(pft)):
            raise ValueError(f"{path}: invalid patch at {pos}")
        sl = slice(pos, pos + count)
        types, canopy_layer, crown_area = pft[sl], layers[sl], crown[sl]
        if (np.any(types < 1) or np.any(types > len(PFT_COLORS))
                or np.any(canopy_layer < 1) or not np.isfinite(crown_area).all()
                or np.any(crown_area < 0)):
            raise ValueError(f"{path}: invalid cohort data at {pos}")
        contributions = {int(p): float(crown_area[(types == p) & (canopy_layer == 1)].sum() / area[pos])
                         for p in np.unique(types)}
        total = sum(contributions.values())
        if total > 1 + 1e-6:
            raise ValueError(f"{path}: canopy exceeds patch area at {pos}: {total}")
        patches.append((float(age[pos]), float(area[pos]), total, contributions))
    print(f"{site}: {len(patches)} patches, restart {date}", flush=True)
    return date, patches


def main():
    with open(Path(HERE).parent / "sites.csv", newline="") as fh:
        names = [row["site"].strip() for row in csv.DictReader(fh, skipinitialspace=True)]
    data = {site: read_canopy(site) for site in names}
    outdir = Path(HERE) / "figures"
    table = outdir / "mortality_restart_canopy_original_sites.csv"
    with table.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(("site", "restart_date", "patch_age_years", "patch_area_m2",
                         "total_canopy_fraction", "pft", "pft_canopy_fraction"))
        for site, (date, patches) in data.items():
            for age, area, total, pfts in patches:
                for pft, fraction in pfts.items():
                    writer.writerow((site, date, age, area, total, pft, fraction))
                if not pfts:
                    writer.writerow((site, date, age, area, total, "", ""))

    fig, axes = plt.subplots(3, 2, figsize=(14, 13.5), squeeze=False)
    all_pfts = sorted({pft for _, patches in data.values()
                       for _, _, _, pfts in patches for pft in pfts})
    for ax, site in zip(axes.flat, names):
        date, patches = data[site]
        for pft in all_pfts:
            points = [(age, area, pfts[pft]) for age, area, _, pfts in patches if pft in pfts]
            if points:
                ages, areas, values = np.asarray(points).T
                ax.scatter(ages, values, s=12 + 120 * np.sqrt(areas / 10000),
                           color=PFT_COLORS[pft - 1], edgecolors="black", linewidths=0.35,
                           zorder=3)
        ax.scatter([p[0] for p in patches], [p[2] for p in patches], marker="x",
                   color="black", s=28, linewidths=1.1, zorder=4)
        ax.set_title(f"{site} — restart {date}")
        ax.set_xlabel("Patch age (years)")
        ax.set_ylabel("Top-layer crown area / patch area")
        ax.set_ylim(-0.06, 1.08)
        ax.grid(alpha=0.25)
    handles = [
        Line2D([], [], marker="x", color="black", linestyle="none", label="Total top-layer canopy"),
        Line2D([], [], marker="o", color="0.5", linestyle="none",
               label="PFT contribution (larger marker = larger patch)"),
    ]
    handles.extend(Line2D([], [], marker="o", linestyle="none", color=PFT_COLORS[pft - 1],
                          label=f"PFT {pft}") for pft in all_pfts)
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=9)
    fig.suptitle("Original sites — mortality member 0001, restart patch canopy cover\n"
                 "PFTs present only below the top layer have zero top-layer cover")
    fig.tight_layout(rect=(0, 0.1, 1, 0.94))
    path = outdir / "mortality_canopy_restart_patch_original_sites.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Saved {path}\nSaved {table}", flush=True)


if __name__ == "__main__":
    main()
