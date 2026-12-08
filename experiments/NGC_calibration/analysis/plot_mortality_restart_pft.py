"""Compare individual mortality-restart patches with monthly APPF age-bin curves.

Restart points use each patch's actual age and sum PFT cohort carbon divided by
patch area. Crosses and dashed lines show the preceding month's APPF / patch
area, at the age-bin lower bound; they are monthly means, not restart values.
"""

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import netCDF4
import numpy as np

from plot_seed_patch_age import BIOMES, HERE
from plot_seed_pft_age_gami import read_snapshot
from plot_seed_vegc import read_gami_bins, read_gami_fits


ORGANS = ("leaf", "fnrt", "sapw", "store", "struct", "repro")
RUNROOT = Path("/cluster/work/users/rosief/noresm")
PFT_COLORS = (
    "#0072B2", "#D55E00", "#6F4E7C", "#009E73", "#E69F00",
    "#7B3294", "#469990", "#F58231", "#B39D00", "#008080",
    "#911EB4", "#B58900", "#00A7B3", "#C2185B", "#704214",
)


def read_patches(site, date):
    year, month = date
    next_year, next_month = (year + 1, 1) if month == 12 else (year, month + 1)
    case = f"{site}_ngc_lh_ninst_appf"
    filename = f"{case}.clm2_0001.r.{next_year:04d}-{next_month:02d}-01-00000.nc"
    path = RUNROOT / case / "run" / filename
    before = path.stat()
    with netCDF4.Dataset(path) as ds:
        counts = np.ma.filled(ds["fates_CohortsPerPatch"][:], -1)
        patch_indices = np.flatnonzero(counts >= 0)
        if len(patch_indices) != int(ds["fates_PatchesPerSite"][0]):
            raise ValueError(f"{path}: inconsistent patch count")
        age = np.ma.filled(ds["fates_age"][:], np.nan)
        area = np.ma.filled(ds["fates_area"][:], np.nan)
        pft = np.ma.filled(ds["fates_pft"][:], -1)
        abundance = np.ma.filled(ds["fates_nplant"][:], np.nan)
        organs = {}
        for organ in ORGANS:
            names = sorted(name for name in ds.variables
                           if name.startswith(f"{organ}_c_val_"))
            if not names:
                raise ValueError(f"{path}: missing {organ} carbon pools")
            organs[organ] = sum(np.ma.filled(ds[name][:], np.nan) for name in names)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise RuntimeError(f"{path}: restart changed during read")
    carbon = sum(organs.values())
    patches = []
    for pos in patch_indices:
        count = int(counts[pos])
        if (not np.isfinite(age[pos]) or age[pos] < 0 or not np.isfinite(area[pos])
                or area[pos] <= 0 or pos + count > len(pft)):
            raise ValueError(f"{path}: invalid patch at {pos}")
        if count == 0:
            continue
        indices = slice(pos, pos + count)
        types = pft[indices]
        plants = abundance[indices]
        mass = carbon[indices]
        if (np.any(types < 1) or np.any(types > 15) or not np.isfinite(plants).all()
                or np.any(plants < 0) or not np.isfinite(mass).all() or np.any(mass < 0)):
            raise ValueError(f"{path}: invalid cohort data at {pos}")
        for kind in np.unique(types):
            mask = types == kind
            biomass = float(np.sum(plants[mask] * mass[mask]))
            patches.append((float(age[pos]), float(area[pos]), int(kind), biomass / area[pos]))
    print(f"{site}: {len(patch_indices)} restart patches, {len(patches)} PFT-patch points ({path})",
          flush=True)
    return patches


def make_figure(group, names, data, fractions, outdir, kind, bins_dir, fits):
    rows = (len(names) + 1) // 2
    fig, axes = plt.subplots(rows, 2, figsize=(14, 4.5 * rows), squeeze=False)
    pfts = sorted({p for site in names if data[site] is not None
                   for p in (set(data[site][0][2]) | {point[2] for point in data[site][1]})})
    colors = {p: PFT_COLORS[p - 1] for p in pfts}
    for ax, site in zip(axes.flat, names):
        result = data[site]
        if result is None:
            ax.text(0.5, 0.5, "No mortality APPF run", ha="center", va="center",
                    transform=ax.transAxes)
        else:
            (date, ages, values, _, _), patches = result
            for p in pfts:
                points = [(age, area, density) for age, area, pft, density in patches if pft == p]
                multiplier = fractions[p - 1] if kind == "aboveground" else 1
                if points:
                    x, area, y = np.asarray(points).T
                    ax.scatter(x, y * multiplier, s=12 + 120 * np.sqrt(area / 10000),
                               color=colors[p], edgecolors="black", linewidths=0.35,
                               alpha=1, zorder=3)
                if p in values:
                    y = values[p] * multiplier
                    present = np.isfinite(y)
                    ax.plot(ages[present], y[present], linestyle="--", marker="x",
                            color=colors[p], linewidth=1.2, markersize=6)
            next_year, next_month = (date[0] + 1, 1) if date[1] == 12 else (date[0], date[1] + 1)
            ax.set_title(f"{site} — restart {next_year:04d}-{next_month:02d}-01; "
                         f"monthly output {date[0]:04d}-{date[1]:02d}")
        if kind == "aboveground":
            ages, median, q25, q75 = read_gami_bins(bins_dir, site).T
            factor = 0.47 * 0.1
            ax.errorbar(ages, median * factor,
                        yerr=[(median - q25) * factor, (q75 - median) * factor],
                        fmt="o", ms=2.5, color="black", ecolor="0.5",
                        elinewidth=0.6, capsize=0, zorder=4)
            a, k, p = fits[site]
            fit_ages = np.arange(0, int(np.ceil(ages.max())) + 1)
            ax.plot(fit_ages, a * (1 - np.exp(-k * fit_ages)) ** p * factor,
                    color="black", linestyle="-", linewidth=1.5)
        ax.set_xlabel("Patch age / age-bin lower bound (years)")
        ax.set_ylabel("Carbon (kg C m$^{-2}$ PFT-present patch)")
        ax.set_ylim(bottom=0)
        ax.grid(alpha=0.25)
    for ax in list(axes.flat)[len(names):]:
        ax.set_visible(False)
    handles = [
        Line2D([], [], marker="o", linestyle="none", color="0.35", label="Restart: patches (larger marker = larger area)"),
        Line2D([], [], marker="x", linestyle="--", color="0.35", label="History: monthly bin mean, joined across gaps"),
    ]
    if kind == "aboveground":
        handles.extend([
            Line2D([], [], marker="o", linestyle="none", color="black",
                   label="GAMI–CCI median, 25–75%"),
            Line2D([], [], color="black", label="GAMI–CCI fit"),
        ])
    handles.extend(Line2D([], [], marker="o", color=colors[p], label=f"PFT {p}") for p in pfts)
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=9)
    variable = "approx. above-ground C" if kind == "aboveground" else "total vegetation C"
    subtitle = "Patch-level restart vs preceding monthly APPF / PFT-present patch area"
    if kind == "aboveground":
        subtitle += "; GAMI–CCI is site above-ground C / land area"
    fig.suptitle(f"{group.replace('_', ' ').title()} — mortality member 0001: {variable}\n"
                 f"{subtitle}")
    fig.tight_layout(rect=(0, 0.12, 1, 0.94))
    path = outdir / f"mortality_{kind}_restart_patch_vs_appf_{group}.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Saved {path}", flush=True)


def main():
    outdir = Path(HERE) / "figures"
    with open(Path(HERE).parent / "params/ensemble/ngc_lh_0000.json") as fh:
        fractions = np.asarray(json.load(fh)["parameters"]["fates_allom_agb_frac"]["data"])
    with open(Path(HERE).parent / "sites.csv", newline="") as fh:
        original = [row["site"].strip() for row in csv.DictReader(fh, skipinitialspace=True)]
    groups = {**BIOMES, "original_sites": original}
    seed_bins = Path("/cluster/work/users/rosief/regrowth_fit_seed")
    original_bins = Path("/cluster/work/users/rosief/regrowth_fit")
    seed_fits = read_gami_fits(seed_bins / "regrowth_fits.csv")
    original_fits = read_gami_fits(original_bins / "regrowth_fits.csv")
    data = {}
    for site in [site for names in groups.values() for site in names]:
        snapshot = read_snapshot(site, fractions, "mortality")
        data[site] = None if snapshot is None else (snapshot, read_patches(site, snapshot[0]))
    table = outdir / "mortality_restart_patch_pft_values.csv"
    with table.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(("site", "snapshot_month", "patch_age_years", "patch_area_m2", "pft",
                         "vegc_kg_c_per_m2_patch", "approx_aboveground_kg_c_per_m2_patch"))
        for site, result in data.items():
            if result is None:
                continue
            date, patches = result[0][0], result[1]
            for age, area, pft, density in patches:
                writer.writerow((site, f"{date[0]:04d}-{date[1]:02d}", age, area, pft,
                                 density, density * fractions[pft - 1]))
    print(f"Saved {table}", flush=True)
    for group, names in groups.items():
        for kind in ("vegc", "aboveground"):
            bins_dir, fits = (original_bins, original_fits) if group == "original_sites" else (seed_bins, seed_fits)
            make_figure(group, names, data, fractions, outdir, kind, bins_dir, fits)


if __name__ == "__main__":
    main()
