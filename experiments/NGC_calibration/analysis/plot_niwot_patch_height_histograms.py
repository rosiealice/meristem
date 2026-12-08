"""Plot tree cohort height distributions for individual Niwot Ridge patches."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_ensemble_restart_regrowth import latest_restarts
from plot_mortality_restart_cohort_height import MEMBER, SUFFIX, read_cohorts
from plot_seed_patch_age import HERE


SITE = "Niwot_Ridge"
HEIGHT_BIN_WIDTH = 2.0


def main():
    restarts = latest_restarts(SITE, SUFFIX)
    if restarts is None:
        raise FileNotFoundError(f"{SITE}_{SUFFIX}: no case")
    date, members = restarts
    points, patches = read_cohorts(dict(members)[MEMBER], include_crown=True)
    if not patches or not points:
        raise ValueError(f"{SITE}: no patches or tree cohorts in restart {date}")
    height_max = np.ceil(max(p[4] for p in points) / HEIGHT_BIN_WIDTH) * HEIGHT_BIN_WIDTH
    height_edges = np.arange(0, height_max + HEIGHT_BIN_WIDTH, HEIGHT_BIN_WIDTH)
    patches.sort(key=lambda patch: (patch[1], patch[0]))
    columns = 5
    rows = (len(patches) + columns - 1) // columns
    fig, axes = plt.subplots(rows, columns, figsize=(18, 3 * rows),
                             squeeze=False, sharex=True, sharey=True)
    axes.flat[0].set_yscale("log")
    outdir = Path(HERE) / "figures"
    table = outdir / "Niwot_Ridge_mortality_0001_patch_tree_density_histograms_log.csv"
    positive_densities = []
    with table.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(("site", "restart_date", "member", "patch_index", "patch_age_years",
                         "patch_area_m2", "cohort_count", "height_lower_m", "height_upper_m",
                         "tree_density_per_ha"))
        for ax, (patch, age, area) in zip(axes.flat, patches):
            cohorts = [p for p in points if p[0] == patch]
            heights = [p[4] for p in cohorts]
            weights = np.asarray([p[5] for p in cohorts]) * 10000 / area
            hist, _ = np.histogram(heights, bins=height_edges, weights=weights)
            if not np.isclose(hist.sum(), weights.sum(), rtol=1e-12, atol=1e-10):
                raise ValueError(f"{SITE}: height histogram omitted tree density in patch {patch}")
            for h_lower, h_upper, density in zip(height_edges[:-1], height_edges[1:], hist):
                writer.writerow((SITE, date, MEMBER, patch, age, area, len(heights),
                                 h_lower, h_upper, float(density)))
            positive = hist > 0
            positive_densities.extend(hist[positive])
            ax.bar(height_edges[:-1][positive], hist[positive], width=HEIGHT_BIN_WIDTH, align="edge",
                   color="#D55E00", edgecolor="white", linewidth=0.5)
            ax.set_title(f"Patch {patch}: {age:.1f} years, {area:.3g} m²\n"
                         f"{len(heights)} tree cohorts", fontsize=9)
            if not heights:
                ax.text(0.5, 0.6, "No tree cohorts", transform=ax.transAxes,
                        ha="center", color="0.4")
            ax.grid(axis="y", alpha=0.25)
            ax.set_axisbelow(True)
        for ax in list(axes.flat)[len(patches):]:
            ax.set_visible(False)
    if not positive_densities:
        raise ValueError(f"{SITE}: no positive tree density for logarithmic scale")
    lower = 10 ** np.floor(np.log10(min(positive_densities) / 1.1))
    upper = 10 ** np.ceil(np.log10(max(positive_densities) * 1.1))
    axes.flat[0].set_ylim(lower, upper)
    fig.supxlabel("Cohort height (m); 2 m bins")
    fig.supylabel("Tree density (individuals ha$^{-1}$ per 2 m height bin)")
    pfts = ", ".join(str(pft) for pft in sorted({p[3] for p in points}))
    fig.suptitle(f"Niwot Ridge — mortality member {MEMBER:04d}, restart {date[:10]}\n"
                 f"Individual patches ordered by age; tree PFTs 1–6 (present: {pfts}); "
                 "shared logarithmic y-axis; zero-density bins omitted", fontsize=14)
    fig.tight_layout(rect=(0.03, 0.04, 1, 0.94))
    path = outdir / "Niwot_Ridge_mortality_0001_patch_tree_density_histograms_log.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Saved {path}\nSaved {table}", flush=True)


if __name__ == "__main__":
    main()
