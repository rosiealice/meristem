"""Plot January FATES_VEGC for seed and/or mortality PPE members.

Optionally overlay GAMI-CCI above-ground carbon age-bin medians,
interquartile ranges and fitted curves, assuming age zero in model year 2000.
Above-ground carbon is not equivalent to total VEGC.
Use --latest to extend each ensemble through its latest available common
January output, up to 2200, from the archive and run directories.
"""

import argparse
import csv
import hashlib
import os
import re
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import netCDF4
import numpy as np

from plot_ppe_timeseries import PPEDIR, hist_dirs
from plot_seed_patch_age import BIOMES, HERE


def read_gami_fits(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    fits = {}
    for row in rows:
        site = row["group"]
        params = np.array([float(row[key]) for key in ("A_Mg_ha", "k", "p")])
        if site in fits or not np.all(np.isfinite(params)) or np.any(params <= 0):
            raise ValueError(f"{path}: duplicate site or invalid fit for {site}")
        fits[site] = params
    return fits


def read_gami_bins(directory, site):
    path = os.path.join(directory, f"regrowth_binned_{site}.csv")
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    bins = []
    for row in rows:
        age, median, q25, q75 = (float(row[key]) for key in ("age_bin", "median", "q25", "q75"))
        if (row["group"] != site or not np.isfinite([age, median, q25, q75]).all()
                or age < 0 or q25 < 0 or not q25 <= median <= q75):
            raise ValueError(f"{path}: invalid age bin or biomass quartiles")
        bins.append((age, median, q25, q75))
    if not bins:
        raise ValueError(f"{path}: no age bins")
    return np.asarray(bins)


def source_signature(paths, members, years):
    digest = hashlib.sha256()
    digest.update(repr((members, list(years))).encode())
    for path in paths:
        stat = os.stat(path)
        digest.update(repr((path, stat.st_size, stat.st_mtime_ns)).encode())
    return digest.hexdigest()


def read_site(site, case_prefix, years, cache_dir):
    case = f"{site}_{case_prefix}_ninst"
    case_dir = os.path.join(PPEDIR, case)
    if not os.path.isdir(case_dir):
        return None

    with open(os.path.join(case_dir, "member_map.txt")) as fh:
        members = [line.split() for line in fh if line.strip()]
    if len(members) != 10 or len({inst for inst, _ in members}) != 10:
        raise ValueError(f"{case}: expected 10 distinct instances in member_map.txt")

    paths = []
    for inst, paramfile in members:
        for year in years:
            filename = f"{case}.clm2_{inst}.h0a.{year}-01.nc"
            candidates = [os.path.join(d, filename) for d in hist_dirs(case)]
            path = next((p for p in candidates if os.path.isfile(p)), None)
            if path is None:
                raise FileNotFoundError(f"{case}, instance {inst}: missing January {year}")
            paths.append(path)
    names = [os.path.splitext(os.path.basename(paramfile))[0] for _, paramfile in members]
    if len(set(names)) != len(names):
        raise ValueError(f"{case}: duplicate member names")
    signature = source_signature(paths, members, years)
    os.makedirs(cache_dir, exist_ok=True)
    cache = os.path.join(cache_dir, f"{case}_{years.start}_{years.stop - 1}.npz")
    if os.path.isfile(cache):
        with np.load(cache, allow_pickle=False) as saved:
            if str(saved["signature"]) == signature:
                cached_names = saved["members"].tolist()
                values = saved["values"]
                if cached_names != names or values.shape != (len(names), len(years)) or not np.isfinite(values).all():
                    raise ValueError(f"{cache}: invalid cached VEGC values")
                print(f"{site} {case_prefix}: loaded cached values", flush=True)
                return dict(zip(names, values))

    values = []
    for member_index, name in enumerate(names):
        member_values = []
        for path in paths[member_index * len(years):(member_index + 1) * len(years)]:
            with netCDF4.Dataset(path) as ds:
                value = ds["FATES_VEGC"][0, 0]
                if np.ma.is_masked(value) or not np.isfinite(value):
                    raise ValueError(f"{path}: invalid FATES_VEGC")
                member_values.append(float(value))
        values.append(member_values)
    if source_signature(paths, members, years) != signature:
        raise RuntimeError(f"{case}: source files changed while reading; retry")
    with tempfile.NamedTemporaryFile(dir=cache_dir, suffix=".npz", delete=False) as fh:
        tmp = fh.name
        try:
            np.savez_compressed(fh, signature=signature, members=names, values=values)
        except BaseException:
            os.unlink(tmp)
            raise
    os.replace(tmp, cache)
    print(f"{site} {case_prefix}: cached {len(names)} members, {len(years)} years", flush=True)
    return dict(zip(names, values))


def latest_years(site, case_prefix):
    case = f"{site}_{case_prefix}_ninst"
    case_dir = os.path.join(PPEDIR, case)
    if not os.path.isdir(case_dir):
        return None
    with open(os.path.join(case_dir, "member_map.txt")) as fh:
        members = [line.split() for line in fh if line.strip()]
    if (len(members) != 10 or any(len(row) != 2 for row in members)
            or len({row[0] for row in members}) != 10):
        raise ValueError(f"{case}: expected 10 distinct instances in member_map.txt")
    available = {row[0]: set() for row in members}
    pattern = re.compile(re.escape(case) + r"\.clm2_(\d{4})\.h0a\.(\d{4})-01\.nc$")
    for directory in hist_dirs(case):
        if not os.path.isdir(directory):
            continue
        with os.scandir(directory) as entries:
            for entry in entries:
                match = pattern.fullmatch(entry.name)
                if match and match[1] in available and entry.is_file():
                    year = int(match[2])
                    if 2000 <= year <= 2200:
                        available[match[1]].add(year)
    common = set.intersection(*available.values())
    if not common:
        raise ValueError(f"{case}: no January output common to all instances")
    end = max(common)
    missing = set(range(2000, end + 1)) - common
    if missing:
        raise ValueError(f"{case}: missing January output for one or more members in {sorted(missing)}")
    if any(max(years, default=-1) != end for years in available.values()):
        print(f"{site} {case_prefix}: some members have later output; using common end {end}",
              flush=True)
    return range(2000, end + 1)


def read_latest_site(site, case_prefix, years, cache_dir, base_stop):
    split = min(years.stop, base_stop)
    first = read_site(site, case_prefix, range(years.start, split), cache_dir)
    if split == years.stop:
        return first
    later = read_site(site, case_prefix, range(split, years.stop), cache_dir)
    if first.keys() != later.keys():
        raise ValueError(f"{site} {case_prefix}: member names differ between periods")
    return {name: np.concatenate((first[name], later[name])) for name in first}


def draw_site(ax, site, coordinates, data_by_ensemble, selected, ensembles, bins, fit):
    lat, lon = coordinates
    ax.set_title(f"{site} ({lat:.2f}°, {lon:.2f}°)")
    missing = []
    colors = plt.colormaps["tab10"].colors
    for ensemble in selected:
        result = data_by_ensemble[ensemble]
        if result is None:
            missing.append(ensemble)
            continue
        years, data = result
        _, _, ensemble_color = ensembles[ensemble]
        for color, member in zip(colors, sorted(data)):
            ax.plot(years, data[member],
                    color=ensemble_color if len(selected) > 1 else color,
                    alpha=0.65 if len(selected) > 1 else 1, label=member)
    if missing:
        ax.text(0.5, 0.95 if ax.lines else 0.5,
                f"No {' or '.join(missing)} run output", ha="center", va="top",
                transform=ax.transAxes)
    if bins is not None:
        ages, median, q25, q75 = bins.T
        factor = 0.47 * 0.1
        ax.errorbar(2000 + ages, median * factor,
                    yerr=[(median - q25) * factor, (q75 - median) * factor],
                    fmt="o", ms=2.5, color="k", ecolor="0.5",
                    elinewidth=0.6, capsize=0, zorder=3,
                    label="GAMI–CCI median, 25–75%")
    if fit is not None:
        a, k, p = fit
        stop = max((data_by_ensemble[e][0].stop for e in selected
                    if data_by_ensemble[e] is not None), default=2100)
        if bins is not None:
            stop = max(stop, 2001 + int(np.ceil(bins[:, 0].max())))
        years = np.arange(2000, stop)
        age = years - 2000
        agb_carbon = a * (1 - np.exp(-k * age)) ** p * 0.47 * 0.1
        ax.plot(years, agb_carbon, color="black", linestyle="--", linewidth=1.5,
                label="GAMI–CCI fitted curve")
    ax.grid(alpha=0.25)


def finish_figure(fig, axes, title, selected, ensembles, plotted, gami, fitted, latest):
    if len(selected) > 1:
        handles = [Line2D([0], [0], color=ensembles[e][2], label=f"{e.title()} PPE")
                   for e in selected if e in plotted]
        if gami:
            handles.append(Line2D([0], [0], color="black", marker="o", linestyle="none",
                                  label="GAMI–CCI median, 25–75%"))
        if fitted:
            handles.append(Line2D([0], [0], color="black", linestyle="--",
                                  label="GAMI–CCI fitted curve"))
        if handles:
            fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=9)
        subtitle = ("January snapshots; end year varies by site and ensemble" if latest else
                    "January snapshots; seed: 2000–2049, mortality: 2000–2099")
    else:
        handles, labels = next(
            (ax.get_legend_handles_labels() for ax in axes
             if any(line.get_label().startswith(("ngc_seed", "ngc_lh")) for line in ax.lines)),
            ([], [])
        )
        if gami and "GAMI–CCI median, 25–75%" not in labels:
            handles.append(Line2D([0], [0], color="black", marker="o", linestyle="none"))
            labels.append("GAMI–CCI median, 25–75%")
        if fitted and "GAMI–CCI fitted curve" not in labels:
            handles.append(Line2D([0], [0], color="black", linestyle="--"))
            labels.append("GAMI–CCI fitted curve")
        if handles:
            fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=9)
        years = ensembles[selected[0]][1]
        subtitle = ("January snapshots; end year varies by site" if latest else
                    f"January snapshots, {years.start}–{years.stop - 1}")
    if gami or fitted:
        subtitle += "; GAMI age 0 = 2000"
    fig.suptitle(f"{title} — {' and '.join(selected)} PPE vegetation carbon\n{subtitle}")
    fig.tight_layout(rect=(0, 0.10, 1, 0.93))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ensemble", choices=("seed", "mortality", "both"), default="seed")
    parser.add_argument("--gami-binned-dir", help="Directory containing regrowth_binned_<site>.csv")
    parser.add_argument("--gami-fits", help="regrowth_fits.csv from fit_global_regrowth.py")
    parser.add_argument("--exclude-sites", nargs="+", default=[], help="Sites to omit from the plots")
    parser.add_argument("--latest", action="store_true",
                        help="Plot through the latest common January output, up to 2200")
    parser.add_argument("--cache-dir", default=os.path.join(HERE, "cache", "vegc"),
                        help="Directory for per-site, per-PPE January VEGC caches")
    args = parser.parse_args()
    unknown = set(args.exclude_sites) - {site for names in BIOMES.values() for site in names}
    if unknown:
        parser.error(f"unknown sites to exclude: {', '.join(sorted(unknown))}")
    fits = read_gami_fits(args.gami_fits) if args.gami_fits else None
    ensembles = {
        "seed": ("ngc_seed", range(2000, 2050), "tab:blue"),
        "mortality": ("ngc_lh", range(2000, 2100), "tab:orange"),
    }
    selected = list(ensembles) if args.ensemble == "both" else [args.ensemble]
    with open(os.path.join(HERE, "..", "sites_regrowth.csv"), newline="") as fh:
        sites = {row["site"]: (float(row["lat"]), float(row["lon"]))
                 for row in csv.DictReader(fh, skipinitialspace=True)}
    outdir = os.path.join(HERE, "figures")
    os.makedirs(outdir, exist_ok=True)
    has_gami = bool(args.gami_binned_dir or fits is not None)
    suffix = "_gami" if has_gami else ""
    if args.latest:
        suffix += "_latest"
    ylabel = ("VEGC / above-ground C" if has_gami else "FATES_VEGC") + " (kg C m$^{-2}$ land)"
    for biome, biome_sites in BIOMES.items():
        names = [site for site in biome_sites if site not in args.exclude_sites]
        if not names:
            print(f"{biome}: all sites excluded", flush=True)
            continue
        fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True, sharey=True)
        for ax in list(axes.flat)[len(names):]:
            ax.set_visible(False)
        expected_members = {}
        plotted = set()
        for ax, site in zip(axes.flat, names):
            bins = read_gami_bins(args.gami_binned_dir, site) if args.gami_binned_dir else None
            if fits is not None and site not in fits:
                raise ValueError(f"{args.gami_fits}: no GAMI fit for {site}")
            fit = fits[site] if fits is not None else None
            data_by_ensemble = {}
            for ensemble in selected:
                prefix, years, _ = ensembles[ensemble]
                actual_years = latest_years(site, prefix) if args.latest else years
                if actual_years is None:
                    data_by_ensemble[ensemble] = None
                    continue
                data = (read_latest_site(site, prefix, actual_years, args.cache_dir, years.stop)
                        if args.latest else read_site(site, prefix, years, args.cache_dir))
                data_by_ensemble[ensemble] = (actual_years, data) if data is not None else None
                if data is None:
                    continue
                print(f"{site} {ensemble}: January {actual_years.start}-{actual_years.stop - 1}",
                      flush=True)
                members = sorted(data)
                if ensemble in expected_members and members != expected_members[ensemble]:
                    raise ValueError(f"{site}: {ensemble} member labels differ from other sites in {biome}")
                expected_members[ensemble] = members
                plotted.add(ensemble)
            draw_site(ax, site, sites[site], data_by_ensemble, selected, ensembles, bins, fit)
            if args.latest:
                ends = [f"{e}: {data_by_ensemble[e][0].stop - 1}"
                        for e in selected if data_by_ensemble[e] is not None]
                if ends:
                    ax.set_title(f"{ax.get_title()}\n{', '.join(ends)}", fontsize=10)
            site_fig, site_ax = plt.subplots(figsize=(8, 5))
            draw_site(site_ax, site, sites[site], data_by_ensemble, selected, ensembles, bins, fit)
            if args.latest and ends:
                site_ax.set_title(f"{site_ax.get_title()}\n{', '.join(ends)}")
            site_ax.set_xlabel("Year (January)")
            site_ax.set_ylabel(ylabel)
            site_plotted = {e for e, data in data_by_ensemble.items() if data is not None}
            finish_figure(site_fig, [site_ax], site, selected, ensembles, site_plotted,
                          bins is not None, fit is not None, args.latest)
            path = os.path.join(outdir, f"{args.ensemble}_vegc_timeseries_site_{site}{suffix}.png")
            site_fig.savefig(path, dpi=150)
            plt.close(site_fig)
            print(f"Saved {path}", flush=True)
        for ax in axes[-1, :]:
            ax.set_xlabel("Year (January)")
        for ax in axes[:, 0]:
            ax.set_ylabel(ylabel)
        if not plotted:
            raise ValueError(f"{biome}: no {args.ensemble} output found")
        finish_figure(fig, axes.flat, biome.replace("_", " ").title(), selected, ensembles, plotted,
                      bool(args.gami_binned_dir), fits is not None, args.latest)
        path = os.path.join(outdir, f"{args.ensemble}_vegc_timeseries_{biome}{suffix}.png")
        fig.savefig(path, dpi=150)
        plt.close(fig)
        print(f"Saved {path}", flush=True)


if __name__ == "__main__":
    main()
