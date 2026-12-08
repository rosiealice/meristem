"""Plot tree cohort height distributions by FATES patch-age class at Niwot Ridge."""

import csv
import json
from pathlib import Path
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_ensemble_restart_regrowth import ROOT, latest_restarts
from plot_mortality_restart_cohort_height import MEMBER, SUFFIX, read_cohorts
from plot_seed_patch_age import HERE


SITE = "Niwot_Ridge"
HEIGHT_BIN_WIDTH = 2.0


def main():
    case = f"{SITE}_{SUFFIX}"
    nl = (ROOT / case / f"user_nl_clm_{MEMBER:04d}").read_text()
    match = re.search(r"(?m)^\s*fates_paramfile\s*=\s*['\"]([^'\"]+)['\"]", nl)
    if not match:
        raise ValueError(f"{case}: missing parameter file for member {MEMBER:04d}")
    with open(match[1]) as fh:
        ages = np.asarray(json.load(fh)["parameters"]["fates_history_ageclass_bin_edges"]["data"],
                          dtype=float)
    if (ages.ndim != 1 or not len(ages) or ages[0] != 0
            or not np.isfinite(ages).all() or np.any(np.diff(ages) <= 0)):
        raise ValueError(f"{match[1]}: invalid patch-age class boundaries")

    restarts = latest_restarts(SITE, SUFFIX)
    if restarts is None:
        raise FileNotFoundError(f"{case}: no case")
    date, members = restarts
    points, patches = read_cohorts(dict(members)[MEMBER], include_crown=True)
    if not patches or not points:
        raise ValueError(f"{case}: no patches or tree cohorts in restart {date}")
    last_class = int(np.searchsorted(ages, max(p[1] for p in patches), side="right") - 1)
    height_max = np.ceil(max(p[4] for p in points) / HEIGHT_BIN_WIDTH) * HEIGHT_BIN_WIDTH
    height_edges = np.arange(0, height_max + HEIGHT_BIN_WIDTH, HEIGHT_BIN_WIDTH)
    outdir = Path(HERE) / "figures"
    table = outdir / "Niwot_Ridge_mortality_0001_cohort_height_histograms.csv"
    rows = (last_class + 4) // 4
    fig, axes = plt.subplots(rows, 4, figsize=(16, 3.2 * rows), squeeze=False, sharex=True, sharey=True)
    with table.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(("site", "restart_date", "member", "age_lower_years", "age_upper_years",
                         "patch_count", "cohort_count", "height_lower_m", "height_upper_m",
                         "cohorts_in_height_bin"))
        for index in range(last_class + 1):
            lower = ages[index]
            upper = ages[index + 1] if index + 1 < len(ages) else np.inf
            age_patches = [p for p in patches if lower <= p[1] < upper]
            cohort_heights = [p[4] for p in points if lower <= p[2] < upper]
            hist, _ = np.histogram(cohort_heights, bins=height_edges)
            if int(hist.sum()) != len(cohort_heights):
                raise ValueError(f"{case}: height histogram omitted cohorts in age class {lower}")
            upper_label = f"{upper:g}" if np.isfinite(upper) else ""
            for h_lower, h_upper, count in zip(height_edges[:-1], height_edges[1:], hist):
                writer.writerow((SITE, date, MEMBER, lower, upper_label, len(age_patches),
                                 len(cohort_heights), h_lower, h_upper, int(count)))
            ax = axes.flat[index]
            ax.bar(height_edges[:-1], hist, width=HEIGHT_BIN_WIDTH, align="edge",
                   color="#D55E00", edgecolor="white", linewidth=0.5)
            age_label = f"{lower:g}–<{upper:g}" if np.isfinite(upper) else f"≥{lower:g}"
            ax.set_title(f"{age_label} years  |  {len(age_patches)} patches, "
                         f"{len(cohort_heights)} cohorts", fontsize=9)
            if not age_patches:
                ax.text(0.5, 0.6, "No patches", transform=ax.transAxes, ha="center", color="0.4")
            elif not cohort_heights:
                ax.text(0.5, 0.6, "No tree cohorts", transform=ax.transAxes, ha="center", color="0.4")
            ax.grid(axis="y", alpha=0.25)
            ax.set_axisbelow(True)
        for ax in list(axes.flat)[last_class + 1:]:
            ax.set_visible(False)
    fig.supxlabel("Cohort height (m); 2 m bins")
    fig.supylabel("Number of cohorts (unweighted)")
    pfts = ", ".join(str(pft) for pft in sorted({p[3] for p in points}))
    fig.suptitle(f"Niwot Ridge — mortality member {MEMBER:04d}, restart {date[:10]}\n"
                 f"Patch-age classes; tree PFTs 1–6 (present: {pfts}); each cohort counts once",
                 fontsize=14)
    fig.tight_layout(rect=(0.03, 0.04, 1, 0.93))
    path = outdir / "Niwot_Ridge_mortality_0001_cohort_height_histograms.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Saved {path}\nSaved {table}", flush=True)


if __name__ == "__main__":
    main()
