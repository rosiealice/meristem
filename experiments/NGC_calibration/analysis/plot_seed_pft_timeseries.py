"""Plot seed member 0001 carbon and GAMI-CCI regrowth by biome.

PFT curves use PFT-present patch area, available from 2050. Site totals and
GAMI-CCI are per unit land area. The PFT above-ground curves approximate all
vegetation carbon as woody biomass when applying fates_allom_agb_frac.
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

from plot_ppe_timeseries import hist_dirs
from plot_seed_patch_age import BIOMES, HERE
from plot_seed_vegc import read_gami_bins, read_gami_fits


def read_site(site):
    case = f"{site}_ngc_seed_ninst"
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
        return None
    years = range(2000, max(files) + 1)
    missing = [year for year in years if year not in files]
    if missing:
        raise FileNotFoundError(f"{case}: missing January output for {missing}")
    paths = [files[year] for year in years]
    totals, aboveground, pfts, areas = [], [], [], []
    for year, path in zip(years, paths):
        before = os.stat(path)
        with netCDF4.Dataset(path) as ds:
            total = ds["FATES_VEGC"][0, 0]
            agb = ds["FATES_VEGC_ABOVEGROUND"][0, 0]
            biomass = np.ma.filled(ds["FATES_VEGC_APPF"][0, :, 0], np.nan)
            pft_map = np.asarray(ds["fates_pftmap_levagepft"][:], dtype=int)
            if (np.ma.is_masked(total) or not np.isfinite(total)
                    or np.ma.is_masked(agb) or not np.isfinite(agb)
                    or biomass.shape != pft_map.shape
                    or not np.isfinite(biomass).all()
                    or np.any(pft_map < 1) or np.any(pft_map > 15)):
                raise ValueError(f"{path}: invalid VEGC or PFT mapping")
            by_pft = np.bincount(pft_map, weights=biomass, minlength=16)
            if not np.isclose(by_pft.sum(), total, rtol=1e-4, atol=1e-6):
                raise ValueError(f"{path}: PFT VEGC sum {by_pft.sum()} != total {total}")
            if year >= 2050:
                area = np.ma.filled(ds["FATES_PATCHAREA_APPF"][0, :, 0], np.nan)
                if (area.shape != pft_map.shape or not np.isfinite(area).all()
                        or np.any(area < 0)):
                    raise ValueError(f"{path}: invalid PFT-present patch areas")
                by_area = np.bincount(pft_map, weights=area, minlength=16)
                if np.any(by_area > 1 + 1e-5):
                    raise ValueError(f"{path}: PFT-present area exceeds site area")
                if np.any((by_area == 0) & (np.abs(by_pft) > 1e-8)):
                    raise ValueError(f"{path}: PFT biomass present with zero patch area")
            else:
                by_area = np.full(16, np.nan)
            totals.append(float(total))
            aboveground.append(float(agb))
            pfts.append(by_pft)
            areas.append(by_area)
        after = os.stat(path)
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise RuntimeError(f"{path}: source file changed while reading; retry")
    print(f"{site}: January {years.start}-{years.stop - 1}, {len(paths)} files", flush=True)
    biomass, area = np.asarray(pfts), np.asarray(areas)
    density = np.divide(biomass, area, out=np.full_like(biomass, np.nan), where=area > 0)
    return np.asarray(list(years)), np.asarray(totals), np.asarray(aboveground), density


def plot_biome(biome, names, sites, fits, bins_dir, outdir, fractions):
    data = {}
    for site in names:
        print(f"{site}: reading seed member 0001", flush=True)
        data[site] = read_site(site)
    pfts = sorted({pft for result in data.values() if result is not None
                   for pft in range(1, 16)
                   if np.any(np.isfinite(result[3][:, pft])
                             & (np.abs(result[3][:, pft]) > 1e-10))})
    colors = {pft: plt.get_cmap("tab20")(pft - 1) for pft in pfts}
    for kind in ("vegc", "aboveground"):
        plot_figure(biome, names, sites, fits, bins_dir, outdir, fractions, data, pfts, colors, kind)


def plot_figure(biome, names, sites, fits, bins_dir, outdir, fractions, data, pfts, colors, kind):
    approximate = kind == "aboveground"
    fig, axes = plt.subplots(2, 2, figsize=(14, 10), sharex=True, sharey=True)
    for ax, site in zip(axes.flat, names):
        lat, lon = sites[site]
        result = data[site]
        end = f" — January {result[0][-1]}" if result is not None else ""
        ax.set_title(f"{site} ({lat:.2f}°, {lon:.2f}°){end}")
        if result is None:
            ax.text(0.5, 0.5, "No seed run output", ha="center", va="center",
                    transform=ax.transAxes)
        else:
            years, total, agb, by_pft = result
            ax.plot(years, agb if approximate else total, color="black", linewidth=2.5)
            for pft in pfts:
                values = by_pft[:, pft] * (fractions[pft - 1] if approximate else 1)
                if np.any(np.isfinite(values) & (np.abs(values) > 1e-10)):
                    ax.plot(years, values, color=colors[pft], linewidth=1.5)

        ages, median, q25, q75 = read_gami_bins(bins_dir, site).T
        factor = 0.47 * 0.1
        ax.errorbar(2000 + ages, median * factor,
                    yerr=[(median - q25) * factor, (q75 - median) * factor],
                    fmt="o", ms=2.5, color="black", ecolor="0.5", elinewidth=0.6,
                    capsize=0, zorder=3)
        a, k, p = fits[site]
        stop = max(2001 + int(np.ceil(ages.max())),
                   result[0][-1] + 1 if result is not None else 2100)
        fit_years = np.arange(2000, stop)
        ax.plot(fit_years, a * (1 - np.exp(-k * (fit_years - 2000))) ** p * factor,
                color="black", linestyle="--", linewidth=1.5)
        ax.grid(alpha=0.25)
    for ax in axes[-1, :]:
        ax.set_xlabel("Year (January)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Carbon (kg C m$^{-2}$)")
    total_label = "Site above-ground C (per land area)" if approximate else "Site VEGC (per land area)"
    handles = [
        Line2D([], [], color="black", linewidth=2.5, label=total_label),
        Line2D([], [], color="black", marker="o", linestyle="none",
               label="GAMI–CCI median, 25–75% (per land area)"),
        Line2D([], [], color="black", linestyle="--", label="GAMI–CCI fitted curve"),
    ]
    handles.extend(Line2D([], [], color=colors[pft], label=f"PFT {pft}") for pft in pfts)
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=9)
    pft_label = "approx. above-ground C" if approximate else "VEGC"
    fig.suptitle(f"{biome.replace('_', ' ').title()} — seed PPE instance 0001\n"
                 f"PFT {pft_label} per PFT-present patch area (from 2050); "
                 "site and GAMI per land area; GAMI age 0 = 2000")
    fig.tight_layout(rect=(0, 0.16, 1, 0.93))
    path = os.path.join(outdir, f"seed_{kind}_pft_patcharea_timeseries_{biome}_gami_latest.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Saved {path}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gami-binned-dir", required=True)
    parser.add_argument("--gami-fits", required=True)
    parser.add_argument("--params", default=os.path.join(HERE, "..", "params", "default_fates_param.json"))
    parser.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    args = parser.parse_args()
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
        plot_biome(biome, names, sites, fits, args.gami_binned_dir, args.outdir, fractions)


if __name__ == "__main__":
    main()
