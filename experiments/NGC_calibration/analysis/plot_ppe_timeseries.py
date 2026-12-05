"""Plot FATES_VEGC, FATES_GPP and FATES_LAI for every PPE member at one or more sites.

Reads the three variables directly from each monthly history file with netCDF4.

Reads both PPE layouts:
  - multi-instance cases (ppe_ninst.sh): <site>_ngc_lh_ninst, files *.clm2_NNNN.<tape>.*.nc
  - one case per member (ppe.sh):        <site>_ngc_lh_NNNN,  files *.clm2.<tape>.*.nc
Members are labelled with their parameter file (member_map.txt for multi-instance cases)
and coloured by fates_mort_bmort from the Latin-hypercube key.

Usage:
    python plot_ppe_timeseries.py [--sites Hyytiala ...] [--years 2000 2010] [--annual]
"""
import argparse
import csv
import glob
import os
import re
from collections import defaultdict
from multiprocessing import Pool

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import netCDF4

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(HERE)
ARCHIVE = "/cluster/work/users/rosief/archive"
RUNROOT = "/cluster/work/users/rosief/noresm"
PPEDIR = "/cluster/work/users/rosief/noresm3_0_beta31a/cime/scripts/ppe_NGC"
PREFIX = "ngc_lh"
KEY = os.path.join(EXP, "params", "ensemble", f"{PREFIX}_key.csv")
VARIABLES = ["FATES_VEGC", "FATES_GPP", "FATES_LAI"]
COLOR_PARAM = "fates_mort_bmort"


def hist_dirs(case):
    return [os.path.join(ARCHIVE, case, "lnd", "hist"), os.path.join(RUNROOT, case, "run")]


def file_year(f):
    return int(re.search(r"\.(\d{4})-\d{2}(-\d{5})?\.nc$", f).group(1))


def find_members(site, tape, years, suffix=""):
    """Return {member_name: [files]} for one site, from either PPE layout.

    suffix selects a variant ensemble, e.g. "_co2x2_cont" for the multi-instance case
    <site>_ngc_lh_ninst_co2x2_cont.
    """
    members = defaultdict(dict)  # member -> {basename: path}; run-dir/archive duplicates collapse

    ninst_case = f"{site}_{PREFIX}_ninst{suffix}"
    inst_to_member = {}
    map_file = os.path.join(PPEDIR, ninst_case, "member_map.txt")
    if os.path.exists(map_file):
        with open(map_file) as fh:
            for line in fh:
                inst, pfile = line.split()
                inst_to_member[inst] = pfile.replace(".json", "")
    for d in hist_dirs(ninst_case):
        for f in glob.glob(os.path.join(d, f"*.clm2_[0-9][0-9][0-9][0-9].{tape}.*.nc")):
            inst = re.search(r"\.clm2_(\d{4})\.", f).group(1)
            members[inst_to_member.get(inst, f"inst_{inst}")].setdefault(os.path.basename(f), f)

    for case_dir in glob.glob(os.path.join(RUNROOT, f"{site}_{PREFIX}_[0-9][0-9][0-9][0-9]")):
        case = os.path.basename(case_dir)
        member = case[len(site) + 1:]
        for d in hist_dirs(case):
            for f in glob.glob(os.path.join(d, f"*.clm2.{tape}.*.nc")):
                members[member].setdefault(os.path.basename(f), f)

    out = {}
    for m, fs in members.items():
        files = [fs[b] for b in sorted(fs)]
        if years:
            files = [f for f in files if years[0] <= file_year(f) <= years[1]]
        if files:
            out[m] = files
    return out


def read_member(files):
    """Read the requested variables from every monthly file and join them in time order."""
    times, values, units = [], {v: [] for v in VARIABLES}, {}
    for f in files:
        with netCDF4.Dataset(f) as d:
            t = d["time"]
            # noleap calendar: days since <base date>; CLM stamps monthly means at the end of the month
            base = int(re.search(r"since (\d+)", t.units).group(1))
            times.append(base + (np.asarray(t[:]) - 1e-6) / 365.0)
            for v in VARIABLES:
                if v in d.variables:
                    values[v].append(np.asarray(d[v][:]).reshape(len(t), -1)[:, 0])
                    units.setdefault(v, getattr(d[v], "units", ""))
    x = np.concatenate(times)
    data = {v: (np.concatenate(values[v]), units[v]) for v in VARIABLES if values[v]}
    return x, data


def load_key():
    if not os.path.exists(KEY):
        return {}
    with open(KEY) as fh:
        return {row["ensemble"]: row for row in csv.DictReader(fh)}


def plot_site(site, tape, years, annual, outdir, key):
    members = find_members(site, tape, years)
    if not members:
        print(f"{site}: no {tape} output found")
        return
    print(f"{site}: {len(members)} members, {sum(len(f) for f in members.values())} files", flush=True)

    vals = [float(key[m][COLOR_PARAM]) for m in members if m in key]
    norm = plt.Normalize(min(vals), max(vals)) if vals else None
    cmap = plt.get_cmap("viridis")

    fig, axes = plt.subplots(len(VARIABLES), 1, figsize=(11, 3.2 * len(VARIABLES)), sharex=True)
    names = sorted(members)
    ncpu = min(len(names), len(os.sched_getaffinity(0)))
    with Pool(ncpu) as pool:
        loaded = pool.map(read_member, [members[m] for m in names])
    for member, (x, data) in zip(names, loaded):
        print(f"  {member}: {len(x)} time steps", flush=True)
        color = cmap(norm(float(key[member][COLOR_PARAM]))) if member in key and norm else None
        for ax, var in zip(axes, VARIABLES):
            if var not in data:
                continue
            y, units = data[var]
            xx = x
            if annual:
                yr = np.floor(x).astype(int)
                xx = np.unique(yr)
                y = np.array([y[yr == k].mean() for k in xx])
            ax.plot(xx, y, lw=1, color=color, label=member)
            ax.set_ylabel(f"{var}\n[{units}]")

    for ax in axes:
        ax.grid(alpha=0.3)
    axes[-1].set_xlabel("Year")
    axes[0].legend(fontsize=7, ncol=5, loc="best")
    if norm:
        fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes, label=COLOR_PARAM, shrink=0.6)
    span = f" {years[0]}-{years[1]}" if years else ""
    fig.suptitle(f"{site} PPE ({len(members)} members, {tape}{span}{', annual mean' if annual else ''})")

    os.makedirs(outdir, exist_ok=True)
    tag = f"_{years[0]}-{years[1]}" if years else ""
    out = os.path.join(outdir, f"ppe_{site}_{tape}{tag}{'_annual' if annual else ''}.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  saved {out}")


def all_sites():
    with open(os.path.join(EXP, "sites.csv")) as fh:
        return [r["site"].strip() for r in csv.DictReader(fh) if r["site"].strip()]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sites", nargs="+", default=None, help="Sites to plot (default: all in sites.csv)")
    p.add_argument("--years", nargs=2, type=int, default=None, metavar=("START", "END"),
                   help="Only use history files from these model years (inclusive)")
    p.add_argument("--tape", default="h0a", help="History tape (default h0a)")
    p.add_argument("--annual", action="store_true", help="Plot annual means instead of monthly values")
    p.add_argument("--outdir", default=os.path.join(HERE, "figures"), help="Output directory for PNGs")
    args = p.parse_args()

    key = load_key()
    for site in args.sites or all_sites():
        plot_site(site, args.tape, args.years, args.annual, args.outdir, key)


if __name__ == "__main__":
    main()
