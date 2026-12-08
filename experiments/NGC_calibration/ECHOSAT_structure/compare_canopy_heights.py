#!/usr/bin/env python3
"""Compare 2020 ECHOSAT area with FATES layer-1 crown area."""

import argparse
import csv
import json
import math
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import netCDF4
import numpy as np

BASE = Path("/cluster/work/users/rosief")
EXPORT = BASE / "git/ECHOSAT_structure/exports/echosat_all_sites_2020.csv"
OUT = Path(__file__).resolve().parent
DEFAULT_PARAMS = OUT.parent / "params/default_fates_param.json"
PARAM = "fates_mort_ip_size_senescence"
CMAP = plt.get_cmap("viridis")


def parameter_values(path):
    with open(path) as f:
        values = np.asarray(json.load(f)["parameters"][PARAM]["data"], dtype=float)
    return values


def member_multiplier(site, suffix, member, default):
    """Return the PFT-shared ip_size multiplier from the parameter file in lnd_in."""
    lnd_in = BASE / "noresm" / f"{site}_{suffix}" / "run" / f"lnd_in_{member:04d}"
    match = re.search(r"(?m)^\s*fates_paramfile\s*=\s*['\"]([^'\"]+)['\"]", lnd_in.read_text())
    if not match:
        raise ValueError(f"{lnd_in}: missing fates_paramfile")
    values = parameter_values(match[1])
    if values.shape != default.shape:
        raise ValueError(f"{match[1]}: unexpected {PARAM} dimensions")
    valid = np.isfinite(default) & (default > 0)
    if not valid.any() or not np.isfinite(values[valid]).all():
        raise ValueError(f"{match[1]}: missing {PARAM} values")
    ratios = values[valid] / default[valid]
    if not np.allclose(ratios, ratios[0], rtol=1e-8, atol=1e-10):
        raise ValueError(f"{match[1]}: PFTs do not share a {PARAM} multiplier")
    return float(ratios[0]), match[1]


def observations():
    with EXPORT.open(newline="") as f:
        rows = list(csv.DictReader(f))
    result = {}
    for site in sorted({r["site"] for r in rows}):
        subset = [r for r in rows if r["site"] == site]
        coverage = [r for r in subset if r["row_type"] == "coverage"]
        bins = [r for r in subset if r["row_type"] == "height_bin"]
        if len(coverage) != 1 or len(coverage) + len(bins) != len(subset):
            raise ValueError(f"{site}: invalid row types or coverage")
        if any(r["year"] != "2020" for r in subset):
            raise ValueError(f"{site}: unexpected observation year")
        total, valid, missing = (float(coverage[0][key]) for key in
                                 ("total_area_m2", "valid_area_m2", "missing_area_m2"))
        if not all(math.isfinite(x) for x in (total, valid, missing)) or total <= 0 or valid <= 0 or missing < -total * 1e-8 or not math.isclose(valid + missing, total, rel_tol=1e-8):
            raise ValueError(f"{site}: invalid coverage")
        hist = {}
        for r in bins:
            low, high, area = (float(r[k]) for k in ("height_lower_m", "height_upper_m", "area_m2"))
            if not all(math.isfinite(v) for v in (low, high, area)) or not low.is_integer() or high != low + 1 or area < 0 or int(low) in hist:
                raise ValueError(f"{site}: invalid bin")
            hist[int(low)] = area / valid
        if not math.isclose(sum(hist.values()), 1, rel_tol=1e-8):
            raise ValueError(f"{site}: observation bins do not sum to valid area")
        result[site] = (hist, valid / total)
    return result


def model(path):
    before = path.stat()
    with netCDF4.Dataset(path) as ds:
        counts = np.ma.filled(ds["fates_CohortsPerPatch"][:], -1)
        positions = np.flatnonzero(counts >= 0)
        if len(positions) != int(ds["fates_PatchesPerSite"][0]):
            raise ValueError(f"{path}: inconsistent patch count")
        areas = np.ma.filled(ds["fates_area"][:], np.nan)
        crowns = np.ma.filled(ds["fates_cohort_area"][:], np.nan)
        heights = np.ma.filled(ds["fates_height"][:], np.nan)
        layers = np.ma.filled(ds["fates_canopy_layer"][:], -1)
        pfts = np.ma.filled(ds["fates_pft"][:], -1)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise RuntimeError(f"{path}: changed while reading")
    hist = {}
    total = uncovered = 0.0
    for i, pos in enumerate(positions):
        end = pos + int(counts[pos])
        area = float(areas[pos])
        if not np.isfinite(area) or area <= 0 or end > len(pfts) or (i + 1 < len(positions) and end > positions[i + 1]):
            raise ValueError(f"{path}: invalid patch {pos}")
        sl = slice(pos, end)
        if (np.any(pfts[sl] < 1) or np.any(pfts[sl] > 15) or np.any(layers[sl] < 1)
                or not np.isfinite(heights[sl]).all() or np.any(heights[sl] < 0)
                or not np.isfinite(crowns[sl]).all() or np.any(crowns[sl] < 0)):
            raise ValueError(f"{path}: invalid cohort in patch {pos}")
        selected = layers[sl] == 1
        c = crowns[sl][selected].copy()
        h = heights[sl][selected]
        crown_area = float(c.sum())
        if crown_area > area * (1 + 1e-6):
            raise ValueError(f"{path}: layer-1 crowns exceed patch area at {pos}: {crown_area / area}")
        if crown_area > area:
            c *= area / crown_area
            crown_area = area
        for height, crown in zip(h, c):
            key = int(np.floor(height))
            hist[key] = hist.get(key, 0.0) + float(crown)
        uncovered += area - crown_area
        total += area
    if total <= 0 or not math.isclose(sum(hist.values()) + uncovered, total, rel_tol=1e-10):
        raise ValueError(f"{path}: model area is not conserved")
    return {k: v / total for k, v in hist.items()}, uncovered / total, total


def rebin(hist, width):
    out = {}
    for low, value in hist.items():
        key = low // width * width
        out[key] = out.get(key, 0.0) + value
    return out


def cumulative(hist, uncovered, low, top):
    """Cumulative area fraction at 1 m bin edges low..top; uncovered area is counted as 0 m height."""
    edges = np.arange(low, top + 1)
    values = np.array([hist.get(h, 0.0) for h in range(low, top)])
    return edges, np.concatenate(([0.0], np.cumsum(values))) + uncovered * (edges >= 0)


def plot_cdf(results, norm, suffix, path):
    nrows = math.ceil(len(results) / 3)
    height = 3.75 * nrows + 2.2
    fig, axes = plt.subplots(nrows, 3, figsize=(16, height), squeeze=False)
    for ax, (site, (observed, _, members, _, date, params)) in zip(axes.flat, results.items()):
        low = min(0, min(observed), *(min(hist, default=0) for hist, _, _ in members))
        top = max(max(observed), *(max(hist, default=0) for hist, _, _ in members)) + 1
        for i, (hist, uncovered, _) in enumerate(members):
            edges, frac = cumulative(hist, uncovered, low, top)
            ax.plot(frac, edges, color=CMAP(norm(params[i][0])), linewidth=1.3)
        edges, obs = cumulative(observed, 0.0, low, top)
        ax.plot(obs, edges, color="black", linewidth=2.4)
        ax.axvline(.5, color="0.6", linewidth=.7, linestyle=":")
        ax.set_title(f"{site.replace('_', ' ')}  |  {date[:10]}", loc="left", weight="bold")
        ax.grid(alpha=.2)
        ax.set_ylim(low, top)
        ax.set_xlim(0, 1.01)
    for ax in list(axes.flat)[len(results):]:
        ax.set_visible(False)
    fig.legend(handles=[Line2D([], [], color="black", linewidth=2.4, label="ECHOSAT 2020")], loc="upper center",
               fontsize=10, frameon=False, bbox_to_anchor=(.5, 1 - 0.85 / height))
    fig.supxlabel("Cumulative fraction of area with height \u2264 y", y=0.45 / height)
    fig.supylabel("Height (m)")
    fig.suptitle(f"ECHOSAT 2020 vs FATES layer-1 vegetation height CDF: {suffix}\n"
                 f"FATES: 10 ensemble members coloured by {PARAM}; all vegetation PFTs",
                 fontsize=15, y=1 - 0.1 / height)
    fig.text(.5, 0.05 / height, "Built from 1 m bins, assuming uniform heights within each bin. ECHOSAT: fraction of valid "
             "pixels. FATES: fraction of total patch area; area without layer-1 crowns is counted as 0 m.\n"
             "Different years, spatial support and observation types: this is a structural comparison, not a year-matched validation.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(.03, 0.75 / height, .9, 1 - 1.3 / height))
    colorbar = fig.colorbar(ScalarMappable(norm=norm, cmap=CMAP),
                            cax=fig.add_axes((.92, 0.75 / height + .05, .015, 1 - 2.05 / height - .1)))
    colorbar.set_label(f"{PARAM} multiplier\n(relative to default; FATES line colour)")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def restarts(site, suffix, requested_date):
    case = f"{site}_{suffix}"
    pattern = re.compile(re.escape(case) + r"\.clm2_(\d{4})\.r\.(\d{4}-\d{2}-\d{2}-\d{5})\.nc$")
    found = {member: {} for member in range(1, 11)}
    for folder in (BASE / "archive" / case / "rest", BASE / "noresm" / case / "run"):
        glob = f"*/{case}.clm2_*.r.*.nc" if folder.name == "rest" else f"{case}.clm2_*.r.*.nc"
        for path in folder.glob(glob):
            match = pattern.fullmatch(path.name)
            if match and int(match[1]) in found:
                found[int(match[1])].setdefault(match[2], path)
    if not any(found.values()):
        return None
    common = set.intersection(*(set(dates) for dates in found.values()))
    if requested_date == "latest":
        if not common:
            raise FileNotFoundError(f"{case}: no restart date common to all ten members")
        date = max(common)
    else:
        date = requested_date
        if date not in common:
            missing = [member for member, dates in found.items() if date not in dates]
            if len(missing) == 10:
                return None
            raise FileNotFoundError(f"{case}: missing members {missing} at {date}")
    return date, [found[member][date] for member in range(1, 11)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suffix", choices=("ngc_lh_ninst", "ngc_lh_ninst_appf"),
                        default="ngc_lh_ninst")
    parser.add_argument("--date", default="latest", help="Restart timestamp, or latest common date (default)")
    parser.add_argument("--bin-width", type=int, default=4, help="Plotted/exported height bin width in m (default 4)")
    args = parser.parse_args()
    if args.bin_width < 1:
        parser.error("--bin-width must be a positive integer")
    w = args.bin_width
    if args.date != "latest" and not re.fullmatch(r"\d{4}-\d{2}-\d{2}-\d{5}", args.date):
        parser.error("--date must be 'latest' or YYYY-MM-DD-SSSSS")
    output_prefix = f"echosat_fates_{args.suffix}_{args.date}_{w}m"
    obs = observations()
    default = parameter_values(DEFAULT_PARAMS)
    results = {}
    missing = []
    for site, (observed, coverage) in obs.items():
        selection = restarts(site, args.suffix, args.date)
        if selection is None:
            missing.append(site)
            continue
        date, paths = selection
        params = [member_multiplier(site, args.suffix, m, default) for m in range(1, 11)]
        results[site] = (observed, coverage, [model(p) for p in paths], paths, date, params)

    if not results:
        raise ValueError(f"No matching {args.suffix} restarts for date {args.date}")
    multipliers = [p[0] for r in results.values() for p in r[5]]
    norm = Normalize(min(multipliers), max(multipliers))
    nrows = math.ceil(len(results) / 3)
    height = 3.75 * nrows + 2.2
    fig, axes = plt.subplots(nrows, 3, figsize=(16, height), squeeze=False)
    distributions = []
    summaries = []
    for ax, (site, (observed, coverage, members, paths, date, params)) in zip(axes.flat, results.items()):
        low = min(0, min(observed), *(min(hist, default=0) for hist, _, _ in members))
        high = max(max(observed), *(max(hist, default=0) for hist, _, _ in members))
        x1 = np.arange(low, high + 1)
        obs_1m = np.array([observed.get(int(h), 0.0) for h in x1])
        model_1m = np.array([[hist.get(int(h), 0.0) for h in x1] for hist, _, _ in members])
        x = np.arange(low // w * w, high // w * w + 1, w)
        binned_obs = rebin(observed, w)
        obs_values = np.array([binned_obs.get(int(h), 0.0) for h in x])
        model_values = np.array([[rebin(hist, w).get(int(h), 0.0) for h in x] for hist, _, _ in members])
        ax.bar(x, obs_values * 100, width=w, align="edge", color="0.75", edgecolor="white", linewidth=.5,
               label="ECHOSAT 2020")
        for i, row in enumerate(model_values):
            present = row > 0
            ax.plot(x[present] + w / 2, row[present] * 100, color=CMAP(norm(params[i][0])), linewidth=1.3,
                    marker="o", markersize=3)
        ax.set_title(f"{site.replace('_', ' ')}  |  {date[:10]}", loc="left", weight="bold")
        ax.grid(axis="y", alpha=.2)
        ax.set_xlim(x[0], x[-1] + w)
        for i, (hist, uncovered, total) in enumerate(members):
            for h, val, mod in zip(x, obs_values, model_values[i]):
                distributions.append((site, args.suffix, date, i + 1, params[i][0], h, h + w, val, mod,
                                      uncovered, paths[i], params[i][1]))
        obs_mean = float(np.dot(x1 + .5, obs_1m))
        canopy_fractions = model_1m.sum(axis=1)
        if np.any(canopy_fractions <= 0):
            raise ValueError(f"{site}: member has no layer-1 crown area")
        model_means = model_1m @ (x1 + .5) / canopy_fractions
        summaries.append((site, args.suffix, date, coverage, obs_mean, model_means.mean(), model_means.min(),
                          model_means.max(), canopy_fractions.mean(), canopy_fractions.min(),
                          canopy_fractions.max(), np.mean([v[1] for v in members])))
    for ax in list(axes.flat)[len(results):]:
        ax.set_visible(False)
    fig.legend(handles=[Patch(color="0.75", label="ECHOSAT 2020")], loc="upper center", fontsize=10,
               frameon=False, bbox_to_anchor=(.5, 1 - 0.85 / height))
    fig.supxlabel(f"Height (m; {w} m bins, lower-inclusive)", y=0.45 / height)
    fig.supylabel("Area (% of valid ECHOSAT / total model patch area)")
    fig.suptitle(f"ECHOSAT 2020 vs FATES layer-1 vegetation: {args.suffix}\n"
                 f"FATES: 10 ensemble members coloured by {PARAM}; all vegetation PFTs",
                 fontsize=15, y=1 - 0.1 / height)
    fig.text(.5, 0.05 / height, "ECHOSAT: land-use input footprint, no land/forest mask; missing pixels excluded. "
             "FATES: uncovered patch area is not assigned a height.\n"
             "Different years, spatial support and observation types: this is a structural comparison, not a year-matched validation.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(.03, 0.75 / height, .9, 1 - 1.3 / height))
    colorbar = fig.colorbar(ScalarMappable(norm=norm, cmap=CMAP),
                            cax=fig.add_axes((.92, 0.75 / height + .05, .015, 1 - 2.05 / height - .1)))
    colorbar.set_label(f"{PARAM} multiplier\n(relative to default; FATES line colour)")
    fig.savefig(OUT / f"{output_prefix}_height_comparison.png", dpi=180)
    plt.close(fig)
    plot_cdf(results, norm, args.suffix, OUT / f"echosat_fates_{args.suffix}_{args.date}_height_cdf.png")
    with (OUT / f"{output_prefix}_height_bins.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("site", "case_suffix", "restart_date", "member", "ip_size_senescence_multiplier",
                         "height_lower_m", "height_upper_m",
                         "echosat_fraction_valid_area", "fates_fraction_patch_area",
                         "fates_uncovered_fraction", "restart_path", "fates_paramfile"))
        writer.writerows(distributions)
    with (OUT / f"{output_prefix}_summary.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("site", "case_suffix", "restart_date", "echosat_valid_fraction", "echosat_mean_height_m",
                         "fates_mean_height_conditional_on_crown_m", "fates_member_min_mean_height_m",
                         "fates_member_max_mean_height_m", "fates_mean_crown_fraction",
                         "fates_min_crown_fraction", "fates_max_crown_fraction", "fates_mean_uncovered_fraction"))
        writer.writerows(summaries)
    print(f"Compared {len(results)} sites, 10 members each.")
    print(f"No {args.suffix} restart for {args.date}:", ", ".join(missing) or "none")
    for row in summaries:
        print(f"{row[0]} ({row[2]}): ECHOSAT mean {row[4]:.1f} m; FATES crown-weighted mean {row[5]:.1f} m; "
              f"FATES uncovered {row[11] * 100:.1f}%; ECHOSAT valid {row[3] * 100:.1f}%")


if __name__ == "__main__":
    main()
