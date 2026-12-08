"""Plot member 0001 VEGC versus patch age from the latest monthly snapshot.

PFT curves use PFT-present patch area. The optional above-ground estimate
applies the woody above-ground fraction to all PFT vegetation carbon.
The site above-ground time series is aligned by assuming year 2000 is age zero.
PFT points are joined across bins with zero PFT-present patch area.
Composition bars normalize FATES_NOCOMP_PATCHAREA_PF at the same snapshot.
"""

import argparse
import csv
import json
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import netCDF4
import numpy as np

from plot_seed_patch_age import BIOMES, HERE
from plot_seed_pft_patcharea import latest_monthly_file
from plot_seed_pft_timeseries import read_site as read_timeseries
from plot_seed_vegc import read_gami_bins, read_gami_fits
from plot_ppe_timeseries import hist_dirs


def read_snapshot(site, fractions, ensemble="seed"):
    if ensemble == "mortality":
        case_dir = os.path.join("/cluster/work/users/rosief/noresm3_0_beta31a/cime/scripts/ppe_NGC",
                                f"{site}_ngc_lh_ninst_appf")
        status = os.path.join(case_dir, "CaseStatus")
        if not os.path.isfile(status):
            print(f"{site}: no mortality APPF case", flush=True)
            return None
        with open(status) as fh:
            if "case.run success" not in fh.read():
                print(f"{site}: mortality APPF case not yet completed", flush=True)
                return None
        latest = latest_monthly_file(site, "ngc_lh", "_appf")
        if latest is None:
            raise FileNotFoundError(f"{site}: completed APPF case has no monthly output")
    else:
        latest = latest_monthly_file(site)
    if latest is None:
        return None
    date, path = latest
    before = os.stat(path)
    with netCDF4.Dataset(path) as ds:
        ages = np.ma.filled(ds["fates_levage"][:], np.nan)
        pft_map = np.asarray(ds["fates_pftmap_levagepft"][:], dtype=int)
        age_map = np.asarray(ds["fates_agmap_levagepft"][:], dtype=int) - 1
        biomass = np.ma.filled(ds["FATES_VEGC_APPF"][0, :, 0], np.nan)
        pft_area = np.ma.filled(ds["FATES_PATCHAREA_APPF"][0, :, 0], np.nan)
        age_area = np.ma.filled(ds["FATES_PATCHAREA_AP"][0, :, 0], np.nan)
        composition = np.ma.filled(ds["FATES_NOCOMP_PATCHAREA_PF"][0, :, 0], np.nan)
    after = os.stat(path)
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise RuntimeError(f"{path}: source file changed while reading; retry")
    if (not np.isfinite(ages).all() or not np.isfinite(biomass).all()
            or not np.isfinite(pft_area).all() or not np.isfinite(age_area).all()
            or biomass.shape != pft_map.shape or biomass.shape != age_map.shape
            or biomass.shape != pft_area.shape or age_area.shape != ages.shape
            or composition.shape != fractions.shape or not np.isfinite(composition).all()
            or np.any(composition < 0) or composition.sum() <= 0
            or np.any(pft_area < 0) or np.any(age_area < 0)
            or np.any(pft_map < 1) or np.any(pft_map > len(fractions))
            or np.any(age_map < 0) or np.any(age_map >= len(ages))):
        raise ValueError(f"{path}: invalid age/PFT biomass, area, or mapping")
    if np.any((pft_area == 0) & (np.abs(biomass) > 1e-8)):
        raise ValueError(f"{path}: biomass present with zero PFT patch area")
    if np.any(pft_area > age_area[age_map] + 1e-6):
        raise ValueError(f"{path}: PFT-present area exceeds age-bin area")

    pft_values = {}
    for pft in np.unique(pft_map):
        mask = pft_map == pft
        indices = age_map[mask]
        if len(np.unique(indices)) != len(indices):
            raise ValueError(f"{path}: duplicate age indices for PFT {pft}")
        if np.any(pft_area[mask] > 0):
            density = np.full(len(ages), np.nan)
            density[indices] = np.divide(
                biomass[mask], pft_area[mask], out=np.full(indices.shape, np.nan),
                where=pft_area[mask] > 0,
            )
            pft_values[pft] = density
    totals = {}
    for kind, values in (("vegc", biomass), ("aboveground", biomass * fractions[pft_map - 1])):
        by_age = np.bincount(age_map, weights=values, minlength=len(ages))
        if np.any((age_area == 0) & (np.abs(by_age) > 1e-8)):
            raise ValueError(f"{path}: biomass present with zero age-bin patch area")
        totals[kind] = np.divide(by_age, age_area, out=np.full(len(ages), np.nan),
                                 where=age_area > 0)
    print(f"{site}: {date[0]:04d}-{date[1]:02d}, {path}", flush=True)
    return date, ages, pft_values, totals, composition / composition.sum()


def read_aboveground_timeseries(site):
    result = read_timeseries(site)
    if result is None:
        return None
    years, _, aboveground, _ = result
    latest = latest_monthly_file(site)
    if latest is not None:
        (year, month), path = latest
        if (year, month) > (int(years[-1]), 1):
            before = os.stat(path)
            with netCDF4.Dataset(path) as ds:
                value = ds["FATES_VEGC_ABOVEGROUND"][0, 0]
                if np.ma.is_masked(value) or not np.isfinite(value):
                    raise ValueError(f"{path}: invalid FATES_VEGC_ABOVEGROUND")
                value = float(value)
            after = os.stat(path)
            if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
                raise RuntimeError(f"{path}: source file changed while reading; retry")
            years = np.append(years, year + (month - 1) / 12)
            aboveground = np.append(aboveground, value)
    return years, aboveground


def read_mortality_timeseries(site, snapshot):
    case = f"{site}_ngc_lh_ninst"
    pattern = re.compile(re.escape(case) + r"\.clm2_0001\.h0a\.(\d{4})-01\.nc$")
    files = {}
    for directory in hist_dirs(case):
        if not os.path.isdir(directory):
            continue
        with os.scandir(directory) as entries:
            for entry in entries:
                match = pattern.fullmatch(entry.name)
                if match and entry.is_file() and int(match[1]) >= 2000:
                    files.setdefault(int(match[1]), entry.path)
    if not files:
        print(f"{site}: no baseline mortality time series", flush=True)
        return None
    end = snapshot[0][0] - 1 if snapshot is not None else max(files)
    years = np.arange(2000, end + 1)
    values = np.full(years.shape, np.nan, dtype=float)
    missing = []
    for index, year in enumerate(years):
        path = files.get(int(year))
        if path is None:
            missing.append(int(year))
            continue
        before = os.stat(path)
        with netCDF4.Dataset(path) as ds:
            value = ds["FATES_VEGC_ABOVEGROUND"][0, 0]
            if np.ma.is_masked(value) or not np.isfinite(value):
                raise ValueError(f"{path}: invalid FATES_VEGC_ABOVEGROUND")
            values[index] = float(value)
        after = os.stat(path)
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise RuntimeError(f"{path}: source file changed while reading; retry")
    if missing:
        print(f"{site}: missing January mortality output for {missing}; leaving gaps", flush=True)
    if snapshot is not None:
        latest = latest_monthly_file(site, "ngc_lh", "_appf")
        if latest is None or latest[0] != snapshot[0]:
            raise RuntimeError(f"{site}: mortality snapshot changed while plotting; retry")
        (year, month), path = latest
        before = os.stat(path)
        with netCDF4.Dataset(path) as ds:
            value = ds["FATES_VEGC_ABOVEGROUND"][0, 0]
            if np.ma.is_masked(value) or not np.isfinite(value):
                raise ValueError(f"{path}: invalid FATES_VEGC_ABOVEGROUND")
            value = float(value)
        after = os.stat(path)
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise RuntimeError(f"{path}: source file changed while reading; retry")
        years = np.append(years, year + (month - 1) / 12)
        values = np.append(values, value)
    return years, values


def plot_biome(biome, names, data, time_data, sites, fits, bins_dir, fractions, outdir, kind,
               ensemble="seed"):
    pfts = sorted({pft for site in names if data[site] is not None
                   for pft in set(data[site][2]) | set(np.flatnonzero(data[site][4] > 0) + 1)})
    colors = {pft: tuple(0.7 * np.asarray(plt.get_cmap("tab20")(pft - 1)[:3]))
              for pft in pfts}
    rows = (len(names) + 1) // 2
    fig = plt.figure(figsize=(14, 6.5 * rows))
    grid = fig.add_gridspec(2 * rows, 2, height_ratios=(0.12, 1) * rows)
    axes = [fig.add_subplot(grid[2 * (i // 2) + 1, i % 2]) for i in range(len(names))]
    bars = [fig.add_subplot(grid[2 * (i // 2), i % 2]) for i in range(len(names))]
    for ax, bar, site in zip(axes, bars, names):
        lat, lon = sites[site]
        result = data[site]
        label = f"{site} ({lat:.2f}°, {lon:.2f}°)"
        if result is None:
            ax.text(0.5, 0.5, f"No {ensemble} APPF snapshot", ha="center", va="center",
                    transform=ax.transAxes)
        else:
            date, ages, pft_values, _, composition = result
            label += f" — {date[0]:04d}-{date[1]:02d}"
            left = 0.0
            for pft, fraction in enumerate(composition, start=1):
                if fraction <= 0:
                    continue
                bar.barh(0, fraction, left=left, height=1, color=colors[pft],
                         edgecolor="white", linewidth=0.5)
                if fraction >= 0.06:
                    color = colors[pft]
                    text_color = "white" if np.dot(color, [0.299, 0.587, 0.114]) < 0.45 else "black"
                    bar.text(left + fraction / 2, 0, str(pft), ha="center",
                             va="center", fontsize=9, color=text_color)
                left += fraction
            for pft, density in pft_values.items():
                values = density * (fractions[pft - 1] if kind == "aboveground" else 1)
                present = np.isfinite(values)
                ax.plot(ages[present], values[present], color=colors[pft], marker="o", markersize=7,
                        linewidth=1.5)
        if result is None:
            bar.text(0.5, 0.5, "No composition data", ha="center", va="center",
                     transform=bar.transAxes)
        bar.set_xlim(0, 1)
        bar.set_ylim(-0.5, 0.5)
        bar.set_yticks([])
        bar.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
        bar.tick_params(axis="x", labelsize=8, length=2)
        bar.set_xlabel("Normalized PFT patch-area fraction, member 0001", fontsize=8)
        bar.set_title(label)

        if time_data[site] is not None:
            years, aboveground = time_data[site]
            ax.plot(years - 2000, aboveground, color="#7030a0",
                    linestyle="-.", linewidth=2)
        year_axis = ax.secondary_xaxis("top", functions=(lambda x: x + 2000, lambda x: x - 2000))
        year_axis.set_xlabel("Simulation year (2000 = age 0)")

        ages, median, q25, q75 = read_gami_bins(bins_dir, site).T
        factor = 0.47 * 0.1
        ax.errorbar(ages, median * factor,
                    yerr=[(median - q25) * factor, (q75 - median) * factor],
                    fmt="o", ms=2.5, color="black", ecolor="0.5", elinewidth=0.6,
                    capsize=0, zorder=3)
        a, k, p = fits[site]
        fit_ages = np.arange(0, int(np.ceil(ages.max())) + 1)
        ax.plot(fit_ages, a * (1 - np.exp(-k * fit_ages)) ** p * factor,
                color="black", linestyle="--", linewidth=1.5)
        ax.grid(alpha=0.25)
    for ax in axes[-2:]:
        ax.set_xlabel("Patch age class lower bound / observed regrowth age (years)")
    for ax in axes[::2]:
        ax.set_ylabel("Carbon (kg C m$^{-2}$)")
    handles = [
        Line2D([], [], color="#7030a0", linestyle="-.", linewidth=2,
               label="Site above-ground C / land area (simulation year)"),
        Line2D([], [], color="black", marker="o", linestyle="none", label="GAMI–CCI median, 25–75%"),
        Line2D([], [], color="black", linestyle="--", label="GAMI–CCI fitted curve"),
    ]
    handles.extend(Line2D([], [], color=colors[pft], marker="o", markersize=7,
                          label=f"PFT {pft}") for pft in pfts)
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=9)
    variable = "approx. above-ground C" if kind == "aboveground" else "VEGC"
    fig.suptitle(f"{biome.replace('_', ' ').title()} — {ensemble} PPE instance 0001, latest monthly snapshot\n"
                 f"{variable}: PFTs per PFT-present area, joined across empty bins; "
                 "GAMI–CCI is above-ground C")
    fig.tight_layout(rect=(0, 0.16, 1, 0.93))
    path = os.path.join(outdir, f"{ensemble}_{kind}_pft_age_{biome}_gami_latest_individual_axes.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Saved {path}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gami-binned-dir", required=True)
    parser.add_argument("--gami-fits", required=True)
    parser.add_argument("--ensemble", choices=("seed", "mortality"), default="seed")
    parser.add_argument("--original-gami-binned-dir")
    parser.add_argument("--original-gami-fits")
    parser.add_argument("--params", default=os.path.join(HERE, "..", "params", "default_fates_param.json"))
    parser.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    args = parser.parse_args()
    if args.ensemble == "mortality" and (not args.original_gami_binned_dir or not args.original_gami_fits):
        parser.error("mortality plots require --original-gami-binned-dir and --original-gami-fits")
    fits = read_gami_fits(args.gami_fits)
    with open(args.params) as fh:
        fractions = np.asarray(json.load(fh)["parameters"]["fates_allom_agb_frac"]["data"], dtype=float)
    if fractions.shape != (15,) or not np.isfinite(fractions).all() or np.any((fractions < 0) | (fractions > 1)):
        raise ValueError(f"{args.params}: invalid fates_allom_agb_frac")
    with open(os.path.join(HERE, "..", "sites_regrowth.csv"), newline="") as fh:
        sites = {row["site"]: (float(row["lat"]), float(row["lon"]))
                 for row in csv.DictReader(fh, skipinitialspace=True)}
    os.makedirs(args.outdir, exist_ok=True)
    for biome, names in BIOMES.items():
        data = {site: read_snapshot(site, fractions, args.ensemble) for site in names}
        time_data = {site: (read_aboveground_timeseries(site) if args.ensemble == "seed"
                            else read_mortality_timeseries(site, data[site])) for site in names}
        for kind in ("vegc", "aboveground"):
            plot_biome(biome, names, data, time_data, sites, fits, args.gami_binned_dir,
                       fractions, args.outdir, kind, args.ensemble)
    if args.ensemble == "mortality":
        with open(os.path.join(HERE, "..", "sites.csv"), newline="") as fh:
            originals = {row["site"].strip(): (float(row["lat"]), float(row["lon"]))
                         for row in csv.DictReader(fh, skipinitialspace=True)}
        names = list(originals)
        data = {site: read_snapshot(site, fractions, args.ensemble) for site in names}
        time_data = {site: read_mortality_timeseries(site, data[site]) for site in names}
        original_fits = read_gami_fits(args.original_gami_fits)
        for kind in ("vegc", "aboveground"):
            plot_biome("original_sites", names, data, time_data, originals, original_fits,
                       args.original_gami_binned_dir, fractions, args.outdir, kind, args.ensemble)


if __name__ == "__main__":
    main()
