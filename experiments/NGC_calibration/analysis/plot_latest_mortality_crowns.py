"""Plot all mortality sites at member 0001's latest available restart."""

import csv
from pathlib import Path

from plot_niwot_cohort_crowns import (
    plot_area_proportional, read_land_use, read_nocomp_pft,
)
from restart_crown_data import MEMBER, ROOT, available_restarts, read_cohorts


SUFFIXES = ("ngc_lh_ninst", "ngc_lh_ninst_appf")
OUTPUT = Path(__file__).resolve().parent / "figures" / "latest_mortality_canopy"


def latest_member_restart(site):
    candidates = []
    for suffix in SUFFIXES:
        found = available_restarts(site, suffix)
        if found is not None:
            candidates.extend((date, suffix, path) for date, path in found[MEMBER].items())
    if not candidates:
        raise FileNotFoundError(f"{site}: no mortality member {MEMBER:04d} restart")
    return max(candidates, key=lambda item: (item[0], item[1] == SUFFIXES[-1]))


def main():
    if not ROOT.is_dir():
        raise FileNotFoundError(f"Mortality case directory not found: {ROOT}")
    sites = set()
    for suffix in SUFFIXES:
        for case in ROOT.glob(f"*_{suffix}"):
            if case.is_dir():
                sites.add(case.name[:-(len(suffix) + 1)])
    if not sites:
        raise FileNotFoundError(f"No mortality cases found in {ROOT}")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    manifest = []
    for site in sorted(sites):
        date, suffix, restart = latest_member_restart(site)
        before = restart.stat()
        points, patches = read_cohorts(restart, include_crown=True, include_non_trees=True)
        labels = read_land_use(restart, len(patches))
        pft_labels = read_nocomp_pft(restart, len(patches))
        after = restart.stat()
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise RuntimeError(f"{restart}: restart changed during read")
        if not patches or not points:
            raise ValueError(f"{site}: no patches or cohorts in restart {date}")
        case = f"{site}_{suffix}"
        stem = f"{site}_mortality_0001_canopy_{date[:10]}"
        plot_area_proportional(site, date, case, "", patches, labels, points, OUTPUT,
                               pft_labels, True, True, False, True, True,
                               output_stem=stem, group_pft=True)
        manifest.append((site, case, date, MEMBER, f"{stem}.png", f"{stem}_patches.csv"))
    with (OUTPUT / "index.csv").open("w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(("site", "case", "restart_date", "member", "figure", "patch_table"))
        writer.writerows(manifest)
    print(f"Saved {len(manifest)} site figures in {OUTPUT}", flush=True)


if __name__ == "__main__":
    main()
