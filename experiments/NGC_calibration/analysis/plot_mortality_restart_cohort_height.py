"""Plot tree cohort heights against patch age for mortality member 0001."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from plot_ensemble_restart_regrowth import latest_restarts
from plot_seed_patch_age import BIOMES, HERE
from restart_crown_data import MEMBER, PFT_COLORS, SUFFIX, read_cohorts


def weighted_height_p95(heights, weights):
    """Return the inverse-CDF 95th percentile, or None without positive weight."""
    heights = np.asarray(heights, dtype=float)
    weights = np.asarray(weights, dtype=float)
    if (heights.ndim != 1 or weights.shape != heights.shape
            or not np.isfinite(heights).all() or np.any(heights < 0)
            or not np.isfinite(weights).all() or np.any(weights < 0)):
        raise ValueError("Invalid cohort heights or weights")
    positive = weights > 0
    heights, weights = heights[positive], weights[positive]
    if not len(heights):
        return None
    order = np.argsort(heights)
    cumulative = np.cumsum(weights[order])
    index = np.searchsorted(cumulative, 0.95 * cumulative[-1], side="left")
    return float(heights[order[index]])


def patch_crown_p95(heights, crown_areas, patch_area):
    """Return crown-only and whole-patch P95, treating non-tree area as zero."""
    heights = np.asarray(heights, dtype=float)
    crown_areas = np.asarray(crown_areas, dtype=float)
    crown_height = weighted_height_p95(heights, crown_areas)
    if not np.isfinite(patch_area) or patch_area <= 0:
        raise ValueError("Invalid patch area")
    total = float(np.sum(crown_areas))
    if total > patch_area * (1 + 1e-6):
        raise ValueError(f"Top-layer tree crown area {total} exceeds patch area {patch_area}")
    without_tree_crown = max(0.0, patch_area - total)
    patch_height = weighted_height_p95(np.append(heights, 0), np.append(crown_areas, without_tree_crown))
    return crown_height, patch_height


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--p95", action="store_true", help="Overlay plant-count-weighted patch P95 height")
    modes.add_argument("--crown-p95", action="store_true",
                       help="Compare tree-count, crown-only, and whole-patch crown-area P95 heights")
    modes.add_argument("--p95-comparison", action="store_true",
                       help="Plot only tree-count and whole-patch crown-area P95 heights")
    args = parser.parse_args()
    crown_mode = args.crown_p95 or args.p95_comparison
    show_p95 = args.p95 or crown_mode
    with open(Path(HERE).parent / "sites.csv", newline="") as fh:
        originals = [row["site"].strip() for row in csv.DictReader(fh, skipinitialspace=True)]
    groups = {**BIOMES, "original_sites": originals}
    sites = list(dict.fromkeys(site for names in groups.values() for site in names))
    data = {}
    for site in sites:
        restarts = latest_restarts(site, SUFFIX)
        if restarts is None:
            data[site] = None
            print(f"{site}: no mortality APPF case", flush=True)
            continue
        date, members = restarts
        path = dict(members)[MEMBER]
        points, patch_info = read_cohorts(path, include_crown=crown_mode)
        data[site] = date, points, patch_info
        print(f"{site}: {date}, {len(points)} tree cohorts", flush=True)

    outdir = Path(HERE) / "figures"
    patch_data = {}
    if show_p95:
        for site, result in data.items():
            if result is None:
                continue
            date, points, patch_info = result
            patches = {}
            for point in points:
                patches.setdefault(point[0], []).append(point)
            patch_data[site] = []
            patch_list = patch_info if crown_mode else [
                (patch, cohorts[0][2], None) for patch, cohorts in patches.items()
            ]
            for patch, age, patch_area in patch_list:
                cohorts = patches.get(patch, [])
                height = weighted_height_p95([p[4] for p in cohorts], [p[5] for p in cohorts])
                total_plants = sum(p[5] for p in cohorts)
                if crown_mode:
                    top = [p for p in cohorts if p[7] == 1]
                    crown_height, patch_height = patch_crown_p95(
                        [p[4] for p in top], [p[6] for p in top], patch_area)
                    total_crown = sum(p[6] for p in top)
                    patch_data[site].append((patch, age, height, total_plants,
                                             crown_height, total_crown, patch_height, patch_area))
                elif height is not None:
                    patch_data[site].append((patch, age, height, total_plants))
            print(f"{site}: {len(patch_data[site])} patches with a defined percentile", flush=True)

    table = outdir / ("mortality_restart_patch_height_p95_comparison_0001.csv" if args.p95_comparison
                      else "mortality_restart_patch_height_crown_p95_0001.csv" if args.crown_p95
                      else "mortality_restart_patch_height_p95_0001.csv" if args.p95
                      else "mortality_restart_cohort_height_0001.csv")
    with table.open("w", newline="") as fh:
        writer = csv.writer(fh)
        if show_p95:
            header = ("site", "restart_date", "member", "patch_index", "patch_age_years",
                      "height_p95_m", "tree_plant_count")
            if crown_mode:
                header += ("top_crown_height_p95_m", "top_tree_crown_area_m2",
                           "whole_patch_tree_height_p95_m", "patch_area_m2")
            writer.writerow(header)
            for site, patches in patch_data.items():
                for patch in patches:
                    writer.writerow((site, data[site][0], MEMBER, *patch))
        else:
            writer.writerow(("site", "restart_date", "member", "patch_index", "cohort_index_in_patch",
                             "patch_age_years", "pft", "height_m"))
            for site, result in data.items():
                if result is not None:
                    date, points, _ = result
                    for point in points:
                        writer.writerow((site, date, MEMBER, *point[:5]))

    for group, names in groups.items():
        rows = (len(names) + 1) // 2
        fig, axes = plt.subplots(rows, 2, figsize=(14, 4.5 * rows), squeeze=False)
        pfts = set()
        for ax, site in zip(axes.flat, names):
            result = data[site]
            if result is None:
                ax.set_title(site)
                ax.text(0.5, 0.5, "No mortality APPF case", ha="center", va="center",
                        transform=ax.transAxes)
            else:
                date, points, _ = result
                if not args.p95_comparison:
                    for pft in sorted({p[3] for p in points}):
                        selected = [p for p in points if p[3] == pft]
                        pfts.add(pft)
                        ax.scatter([p[2] for p in selected], [p[4] for p in selected],
                                   s=24, color=PFT_COLORS[pft - 1], edgecolors="black",
                                   linewidths=0.25, alpha=0.8)
                if show_p95:
                    patches = patch_data[site]
                    count_patches = [p for p in patches if p[2] is not None]
                    ax.scatter([p[1] for p in count_patches], [p[2] for p in count_patches],
                               s=110, marker="*", color="black", edgecolors="white",
                               linewidths=0.8, zorder=5)
                    if crown_mode:
                        if args.crown_p95:
                            crown_patches = [p for p in patches if p[4] is not None]
                            ax.scatter([p[1] for p in crown_patches], [p[4] for p in crown_patches],
                                       s=75, marker="x", color="#FF00B8", linewidths=1.8, zorder=6)
                        if args.p95_comparison:
                            ax.scatter([p[1] for p in patches], [p[6] for p in patches],
                                       s=95, marker="D", facecolors="none", edgecolors="#008C9E",
                                       linewidths=1.6, zorder=4)
                        else:
                            ax.scatter([p[1] for p in patches], [p[6] for p in patches],
                                       s=55, marker="D", color="#00D9ED", edgecolors="black",
                                       linewidths=0.8, zorder=7)
                ax.set_title(f"{site} — restart {date[:10]}")
            ax.set_xlabel("Patch age (years)")
            ax.set_ylabel("Height (m)" if args.p95_comparison else "Cohort height (m)")
            ax.set_ylim(bottom=-max(0.5, ax.get_ylim()[1] * 0.03) if crown_mode else 0)
            ax.grid(alpha=0.25)
        for ax in list(axes.flat)[len(names):]:
            ax.set_visible(False)
        handles = [Line2D([], [], marker="o", linestyle="none", color=PFT_COLORS[pft - 1],
                          label=f"PFT {pft}") for pft in sorted(pfts)]
        if show_p95:
            handles.append(Line2D([], [], marker="*", linestyle="none", color="black",
                                  markersize=12, label="Tree-count P95"))
        if args.crown_p95:
            handles.append(Line2D([], [], marker="x", linestyle="none", color="#FF00B8",
                                  markersize=8, markeredgewidth=1.8, label="Crown-only P95"))
        if crown_mode:
            if args.p95_comparison:
                handles.append(Line2D([], [], marker="D", linestyle="none", color="#008C9E",
                                      markerfacecolor="none", markeredgewidth=1.6,
                                      markersize=8, label="Whole-patch P95"))
            else:
                handles.append(Line2D([], [], marker="D", linestyle="none", color="#00D9ED",
                                      markeredgecolor="black", markersize=8, label="Whole-patch P95"))
        fig.legend(handles=handles, loc="lower center", ncol=5)
        if args.p95_comparison:
            subtitle = "Tree PFTs 1–6; whole-patch P95 assigns zero to area without top-layer tree crowns"
        else:
            subtitle = ("Tree cohorts (PFTs 1–6); fixed marker size, no age bins"
                        + ("; P95 weighted by trees, crowns and whole patch" if args.crown_p95
                           else "; stars: tree-count-weighted patch P95" if args.p95 else ""))
        fig.suptitle(f"{group.replace('_', ' ').title()} — mortality member 0001\n{subtitle}")
        fig.tight_layout(rect=(0, 0.06, 1, 0.94))
        suffix = ("_p95_comparison" if args.p95_comparison else "_crown_p95" if args.crown_p95
                  else "_p95" if args.p95 else "")
        path = outdir / f"mortality_restart_cohort_height_0001_{group}{suffix}.png"
        fig.savefig(path, dpi=150)
        plt.close(fig)
        print(f"Saved {path}", flush=True)
    print(f"Saved {table}", flush=True)


if __name__ == "__main__":
    main()
