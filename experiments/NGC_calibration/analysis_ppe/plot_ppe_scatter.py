"""Scatter FATES_VEGC at the end of the run against each PPE parameter multiplier, one figure per site.

Each figure has three panels, one per parameter in PARAMS. The x value is the Latin-hypercube
multiplier from the key file. End-of-run VEGC is the mean over the final 12 monthly values.
Only sites where every member has the full set of monthly files are plotted, unless --sites is given.

Usage:
    python plot_ppe_scatter.py [--sites Harvard ...] [--tape h0a] [--outdir figures]
"""
import argparse
import os
from multiprocessing import Pool

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_ppe_timeseries import HERE, all_sites, find_members, load_key, read_member

PARAMS = ["fates_mort_ip_size_senescence", "fates_mort_bmort", "fates_mort_r_size_senescence"]
TARGET = "FATES_VEGC"
MONTHS_PER_RUN = 1200  # 100 years of monthly output
END_WINDOW = 12


def end_vegc(files):
    _, data = read_member(files)
    vals, _ = data[TARGET]
    return float(np.mean(vals[-END_WINDOW:]))


def complete_sites(tape):
    """Sites where every member has all monthly files."""
    out = []
    for site in all_sites():
        members = find_members(site, tape, None)
        if members and all(len(f) >= MONTHS_PER_RUN for f in members.values()):
            out.append(site)
    return out


def plot_site(site, tape, key, outdir, pool):
    members = find_members(site, tape, None)
    names = sorted(m for m in members if m in key)
    if not names:
        print(f"{site}: no members matched the key")
        return
    vegc = pool.map(end_vegc, [members[m] for m in names])

    fig, axes = plt.subplots(1, len(PARAMS), figsize=(4.2 * len(PARAMS), 4), sharey=True)
    for ax, param in zip(axes, PARAMS):
        x = [float(key[m][param]) for m in names]
        ax.scatter(x, vegc, s=30)
        ax.set_xlabel(f"{param} multiplier")
        ax.set_xlim(0, 1)
        ax.grid(alpha=0.3)
    axes[0].set_ylabel(f"{TARGET} end of run\n(mean of final 12 months) [kg C m-2]")
    fig.suptitle(f"{site}: end-of-run {TARGET} vs parameter ({len(names)} members)")
    fig.tight_layout()

    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"scatter_{site}_{tape}_VEGC_end.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"{site}: saved {out}", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sites", nargs="+", default=None, help="Sites to plot (default: all complete sites)")
    p.add_argument("--tape", default="h0a")
    p.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    args = p.parse_args()

    sites = args.sites or complete_sites(args.tape)
    print("sites:", ", ".join(sites), flush=True)
    key = load_key()
    ncpu = len(os.sched_getaffinity(0))
    with Pool(max(1, min(10, ncpu))) as pool:
        for site in sites:
            plot_site(site, args.tape, key, args.outdir, pool)


if __name__ == "__main__":
    main()
