"""Plot mortality restart patch carbon, coloured by size-senescence multiplier."""

import csv
import json
from pathlib import Path
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D
import numpy as np

from plot_ensemble_restart_regrowth import ROOT, latest_restarts, read_member
from plot_seed_patch_age import BIOMES, HERE


PARAM = "fates_mort_ip_size_senescence"
SUFFIX = "ngc_lh_ninst_appf"
MARKERS = ("o", "^", "s", "D", "P", "v", "X", "<", ">", "p", "h", "*", "d", "8", "H")


def member_multiplier(site, member, default):
    nl = (ROOT / f"{site}_{SUFFIX}" / f"user_nl_clm_{member:04d}").read_text()
    match = re.search(r"(?m)^\s*fates_paramfile\s*=\s*['\"]([^'\"]+)['\"]", nl)
    if not match:
        raise ValueError(f"{site}: missing parameter file for member {member:04d}")
    with open(match[1]) as fh:
        values = np.asarray(json.load(fh)["parameters"][PARAM]["data"], dtype=float)
    if values.shape != default.shape:
        raise ValueError(f"{match[1]}: unexpected {PARAM} dimensions")
    valid = np.isfinite(default) & (default > 0)
    if not valid.any() or not np.isfinite(values[valid]).all():
        raise ValueError(f"{match[1]}: missing {PARAM} values")
    ratios = values[valid] / default[valid]
    if not np.allclose(ratios, ratios[0], rtol=1e-8, atol=1e-10):
        raise ValueError(f"{match[1]}: PFTs do not share an {PARAM} multiplier")
    return float(ratios[0])


def main():
    base = Path(HERE).parent
    with open(base / "params/default_fates_param.json") as fh:
        default = np.asarray(json.load(fh)["parameters"][PARAM]["data"], dtype=float)
    with open(base / "sites.csv", newline="") as fh:
        originals = [row["site"].strip() for row in csv.DictReader(fh, skipinitialspace=True)]
    groups = {**BIOMES, "original_sites": originals}
    sites = list(dict.fromkeys(site for names in groups.values() for site in names))
    data = {}
    member_values = {}
    for site in sites:
        restarts = latest_restarts(site, SUFFIX)
        if restarts is None:
            print(f"{site}: no mortality APPF case", flush=True)
            data[site] = None
            continue
        date, members = restarts
        points = []
        for member, path in members:
            multiplier = member_multiplier(site, member, default)
            if member in member_values and not np.isclose(member_values[member], multiplier):
                raise ValueError(f"{site}: member {member:04d} has a different {PARAM} multiplier")
            member_values[member] = multiplier
            points.extend((member, *point) for point in read_member(site, SUFFIX, member, path))
        data[site] = (date, points)
        print(f"{site}: {date}, {len(members)} members, {len(points)} PFT-patch points", flush=True)

    ordered = sorted(member_values, key=member_values.get)
    if len(ordered) != 10 or len(set(member_values.values())) != 10:
        raise ValueError("Expected ten members with distinct size-senescence multipliers")
    ranks = {member: rank for rank, member in enumerate(ordered)}
    cmap = ListedColormap(plt.get_cmap("viridis")(np.linspace(0.03, 0.97, len(ordered))))
    norm = BoundaryNorm(np.arange(len(ordered) + 1) - 0.5, cmap.N)
    outdir = Path(HERE) / "figures"
    table = outdir / "mortality_restart_ip_size_patch_values.csv"
    with table.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(("site", "restart_date", "member", "ip_size_multiplier",
                         "patch_age_years", "patch_area_m2", "pft",
                         "aboveground_kg_c_per_m2_patch"))
        for site, result in data.items():
            if result is not None:
                date, points = result
                for member, age, area, pft, density in points:
                    writer.writerow((site, date, member, member_values[member], age, area, pft, density))
    for group, names in groups.items():
        rows = (len(names) + 1) // 2
        fig, axes = plt.subplots(rows, 2, figsize=(15.5, 4.5 * rows), squeeze=False)
        pfts = set()
        for ax, site in zip(axes.flat, names):
            result = data[site]
            if result is None:
                ax.set_title(site)
                ax.text(0.5, 0.5, "No mortality APPF case", ha="center", va="center",
                        transform=ax.transAxes)
            else:
                date, points = result
                for pft in sorted({p[3] for p in points}):
                    selected = [p for p in points if p[3] == pft]
                    pfts.add(pft)
                    ax.scatter([p[1] for p in selected], [p[4] for p in selected],
                               c=[ranks[p[0]] for p in selected], cmap=cmap, norm=norm,
                               marker=MARKERS[pft - 1], s=28, edgecolors="black", linewidths=0.3)
                ax.set_title(f"{site} — restart {date[:10]}")
            ax.set_xlabel("Patch age (years)")
            ax.set_ylabel("Above-ground PFT C (kg C m$^{-2}$ patch)")
            ax.set_ylim(bottom=0)
            ax.grid(alpha=0.25)
        for ax in list(axes.flat)[len(names):]:
            ax.set_visible(False)
        fig.subplots_adjust(left=0.07, right=0.81, top=0.91, bottom=0.13, hspace=0.36, wspace=0.27)
        color_axis = fig.add_axes((0.85, 0.2, 0.025, 0.63))
        colorbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=color_axis,
                                ticks=np.arange(len(ordered)))
        colorbar.ax.set_yticklabels([f"{member_values[m]:.4f}  ({m:04d})" for m in ordered])
        colorbar.set_label("ip_size multiplier (member ID)\nordered ranks; equal colour intervals")
        handles = [Line2D([], [], linestyle="none", marker=MARKERS[pft - 1],
                          color="0.35", label=f"PFT {pft}") for pft in sorted(pfts)]
        fig.legend(handles=handles, loc="lower center", ncol=7, fontsize=9)
        fig.suptitle(f"{group.replace('_', ' ').title()} — mortality ensemble\n"
                     "Restart patches; fixed marker size, no age bins")
        path = outdir / f"mortality_aboveground_restart_ip_size_{group}.png"
        fig.savefig(path, dpi=150)
        plt.close(fig)
        print(f"Saved {path}", flush=True)
    print(f"Saved {table}", flush=True)


if __name__ == "__main__":
    main()
