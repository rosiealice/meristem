"""Plot unbinned PFT above-ground carbon for every available ensemble member."""

import csv
import json
from pathlib import Path
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import netCDF4
import numpy as np

from plot_mortality_restart_pft import PFT_COLORS
from plot_seed_patch_age import BIOMES, HERE
from restart_crown_data import ROOT, latest_restarts


ENSEMBLES = {"seed": ("ngc_seed_ninst", "o"), "mortality": ("ngc_lh_ninst_appf", "^")}
ORGANS = ("leaf", "sapw", "struct", "store")


def read_member(site, suffix, member, path):
    case = f"{site}_{suffix}"
    nl = (ROOT / case / f"user_nl_clm_{member:04d}").read_text()
    match = re.search(r"(?m)^\s*fates_paramfile\s*=\s*['\"]([^'\"]+)['\"]", nl)
    if not match:
        raise ValueError(f"{case}: missing parameter file for member {member:04d}")
    with open(match[1]) as fh:
        fractions = np.asarray(json.load(fh)["parameters"]["fates_allom_agb_frac"]["data"], dtype=float)
    if fractions.shape != (15,) or not np.isfinite(fractions).all() or np.any((fractions < 0) | (fractions > 1)):
        raise ValueError(f"{match[1]}: invalid above-ground fractions")
    before = path.stat()
    with netCDF4.Dataset(path) as ds:
        counts = np.ma.filled(ds["fates_CohortsPerPatch"][:], -1)
        positions = np.flatnonzero(counts >= 0)
        if len(positions) != int(ds["fates_PatchesPerSite"][0]):
            raise ValueError(f"{path}: inconsistent patch count")
        ages = np.ma.filled(ds["fates_age"][:], np.nan)
        areas = np.ma.filled(ds["fates_area"][:], np.nan)
        pft = np.ma.filled(ds["fates_pft"][:], -1)
        abundance = np.ma.filled(ds["fates_nplant"][:], np.nan)
        organs = {}
        for organ in ORGANS:
            names = sorted(name for name in ds.variables if name.startswith(f"{organ}_c_val_"))
            if not names:
                raise ValueError(f"{path}: missing {organ} carbon")
            organs[organ] = sum(np.ma.filled(ds[name][:], np.nan) for name in names)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise RuntimeError(f"{path}: restart changed during read")
    points = []
    for pos in positions:
        count = int(counts[pos])
        if (not np.isfinite(ages[pos]) or ages[pos] < 0 or not np.isfinite(areas[pos])
                or areas[pos] <= 0 or pos + count > len(pft)):
            raise ValueError(f"{path}: invalid patch at {pos}")
        sl = slice(pos, pos + count)
        types = pft[sl]
        plants = abundance[sl]
        masses = [organs[organ][sl] for organ in ORGANS]
        if (np.any(types < 1) or np.any(types > len(fractions))
                or not np.isfinite(plants).all() or np.any(plants < 0)
                or any(not np.isfinite(m).all() or np.any(m < 0) for m in masses)):
            raise ValueError(f"{path}: invalid cohort at {pos}")
        for kind in np.unique(types):
            mask = types == kind
            leaf, sapw, struct, store = (mass[mask] for mass in masses)
            aboveground = leaf + (sapw + struct + store) * fractions[int(kind) - 1]
            density = float(np.sum(plants[mask] * aboveground) / areas[pos])
            points.append((float(ages[pos]), float(areas[pos]), int(kind), density))
    return points


def main():
    with open(Path(HERE).parent / "sites.csv", newline="") as fh:
        originals = [row["site"].strip() for row in csv.DictReader(fh, skipinitialspace=True)]
    groups = {**BIOMES, "original_sites": originals}
    sites = list(dict.fromkeys(site for group in groups.values() for site in group))
    data = {}
    for site in sites:
        for ensemble, (suffix, _) in ENSEMBLES.items():
            restarts = latest_restarts(site, suffix)
            if restarts is None:
                print(f"{site}: no {ensemble} case", flush=True)
                data[site, ensemble] = None
                continue
            date, members = restarts
            points = [(member, *point) for member, path in members
                      for point in read_member(site, suffix, member, path)]
            data[site, ensemble] = (date, points)
            print(f"{site}: {ensemble} {date}, {len(members)} members, {len(points)} PFT-patch points", flush=True)
    outdir = Path(HERE) / "figures"
    table = outdir / "ensemble_restart_aboveground_patch_values.csv"
    with table.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(("site", "ensemble", "restart_date", "member", "patch_age_years",
                         "patch_area_m2", "pft", "aboveground_kg_c_per_m2_patch"))
        for (site, ensemble), result in data.items():
            if result is not None:
                date, points = result
                for point in points:
                    writer.writerow((site, ensemble, date, *point))
    for group, names in groups.items():
        fig, axes = plt.subplots((len(names) + 1) // 2, 2,
                                 figsize=(14, 4.5 * ((len(names) + 1) // 2)), squeeze=False)
        pfts = set()
        for ax, site in zip(axes.flat, names):
            titles = []
            for ensemble, (_, marker) in ENSEMBLES.items():
                result = data[site, ensemble]
                if result is None:
                    titles.append(f"{ensemble}: unavailable")
                    continue
                date, points = result
                titles.append(f"{ensemble}: {date[:10]}")
                for pft in sorted({p[3] for p in points}):
                    selected = [(p[1], p[4]) for p in points if p[3] == pft]
                    ages, values = np.asarray(selected).T
                    pfts.add(pft)
                    ax.scatter(ages, values, s=22, marker=marker, color=PFT_COLORS[pft - 1],
                               edgecolors="black", linewidths=0.25, alpha=0.8)
            ax.set_title(f"{site} — {', '.join(titles)}", fontsize=9)
            ax.set_xlabel("Patch age (years)")
            ax.set_ylabel("Above-ground PFT C (kg C m$^{-2}$ patch)")
            ax.set_ylim(bottom=0)
            ax.grid(alpha=0.25)
        for ax in list(axes.flat)[len(names):]:
            ax.set_visible(False)
        handles = [Line2D([], [], marker=marker, linestyle="none", color="0.35",
                          label=f"{ensemble}: 10 members") for ensemble, (_, marker) in ENSEMBLES.items()]
        handles.extend(Line2D([], [], marker="o", linestyle="none", color=PFT_COLORS[pft - 1],
                              label=f"PFT {pft}") for pft in sorted(pfts))
        fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=9)
        fig.suptitle(f"{group.replace('_', ' ').title()} — seed and mortality ensembles\n"
                     "Individual restart patches, fixed marker size; no age bins")
        fig.tight_layout(rect=(0, 0.1, 1, 0.94))
        path = outdir / f"ensemble_aboveground_restart_regrowth_{group}.png"
        fig.savefig(path, dpi=150)
        plt.close(fig)
        print(f"Saved {path}", flush=True)
    print(f"Saved {table}", flush=True)


if __name__ == "__main__":
    main()
