"""Change in per-PFT vegetation carbon over a run against each PPE parameter multiplier.

For each PFT, VEGC is FATES_VEGC_APPF summed over the patch-age classes that belong to that PFT
(fates_pftmap_levagepft). delta = mean over the final END_WINDOW months minus the mean over the
first END_WINDOW months. One figure per site: rows are parameters, columns are PFTs 1-6.

Usage:
    python plot_ppe_delta_vegc_pft.py [--sites Harvard ...] [--suffix _co2x2_cont] [--pfts 1 2 ...]
"""
import argparse
import os
from functools import partial
from multiprocessing import Pool

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4
import numpy as np

from plot_ppe_scatter import END_WINDOW, N_EMULATOR, PARAMS, draw_column, emulate, site_label
from plot_ppe_timeseries import HERE, all_sites, find_members, load_key

PFT_VAR = "FATES_VEGC_APPF"
PFT_MAP = "fates_pftmap_levagepft"


def read_pft_vegc(files):
    """Per-month vegetation carbon (time x PFT) from a list of monthly files, PFT index from 1."""
    rows = []
    with netCDF4.Dataset(files[0]) as d:
        pftmap = np.asarray(d[PFT_MAP][:], dtype=int)
    n_pft = int(pftmap.max())
    for f in files:
        with netCDF4.Dataset(f) as d:
            appf = np.asarray(d[PFT_VAR][:], dtype=float).reshape(-1, pftmap.size)
        for t in range(appf.shape[0]):
            rows.append([appf[t, pftmap == k].sum() for k in range(1, n_pft + 1)])
    return np.array(rows)


def delta_pft_vegc(files, relative=False):
    """Per-PFT (end - beg), or (end - beg) / beg when relative=True. Reads only the two windows."""
    beg = read_pft_vegc(files[:END_WINDOW]).mean(axis=0)
    end = read_pft_vegc(files[-END_WINDOW:]).mean(axis=0)
    diff = end - beg
    if not relative:
        return diff
    return np.where(beg > 0, diff / np.where(beg > 0, beg, 1.0), np.nan)


def site_pft_fits(site, suffix, key, pool, n_emulator, relative):
    members = find_members(site, "h0a", None, suffix)
    names = sorted(m for m in members if m in key)
    if not names:
        print(f"{site}: no members matched the key for suffix '{suffix}'", flush=True)
        return None
    print(f"{site}: reading {len(names)} members", flush=True)
    deltas = np.array(list(pool.imap(partial(delta_pft_vegc, relative=relative),
                                     [members[m] for m in names])))
    X = np.array([[float(key[m][p]) for p in PARAMS] for m in names])
    fits = {}
    for k in range(deltas.shape[1]):
        y = deltas[:, k]
        if np.all(np.isnan(y)) or np.all(y == 0):
            fits[k + 1] = {"absent": True}
            continue
        ok = np.isfinite(y)
        if ok.sum() < 3:
            print(f"{site} PFT {k + 1}: only {int(ok.sum())} member(s) with nonzero start, skipping", flush=True)
            fits[k + 1] = {"absent": True}
            continue
        if not ok.all():
            print(f"{site} PFT {k + 1}: dropping {int((~ok).sum())} member(s) with zero start value", flush=True)
        Xk, yk = X[ok], y[ok]
        Xs, ys, gp, loo_r2 = emulate(Xk, yk, n_emulator)
        fits[k + 1] = {"X": Xk, "vegc": yk, "Xs": Xs, "ys": ys, "loo_r2": loo_r2}
    return fits


def plot_pft(pft, site_fits, suffix, relative, outdir, n_emulator):
    """One figure per PFT: rows are parameters, columns are the sites where this PFT is present."""
    sites = list(site_fits)
    nrow, ncol = len(PARAMS), len(sites)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.0 * ncol, 2.8 * nrow + 0.8), squeeze=False)
    for j, site in enumerate(sites):
        col = axes[:, j]
        fit = site_fits[site][pft]
        draw_column(col, fit, n_emulator)
        col[0].set_title(f"{site_label(site)} (LOO R2 {fit['loo_r2']:.2f})", fontsize=9)
    unit = "(end - beg) / beg" if relative else "end - beg [kg C m-2]"
    for i in range(nrow):
        axes[i, 0].set_ylabel(f"VEGC change {unit}\n{PARAMS[i]}", fontsize=8)
    axes[0, 0].legend(fontsize=7)
    run = suffix.lstrip("_") or "baseline"
    fig.suptitle(f"PFT {pft}: change in VEGC (last 12 months vs first 12 months), {run}")
    fig.tight_layout()

    os.makedirs(outdir, exist_ok=True)
    tag = "relDVEGC_pft" if relative else "dVEGC_pft"
    out = os.path.join(outdir, f"scatter_PFT{pft}_h0a_{tag}{suffix}.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"saved {out}", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sites", nargs="+", default=None, help="Sites to plot (default: all sites)")
    p.add_argument("--suffix", default="_co2x2_cont", help="Variant case suffix ('' for baseline)")
    p.add_argument("--pfts", nargs="+", type=int, default=[1, 2, 3, 4, 5, 6])
    p.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    p.add_argument("--n-emulator", type=int, default=N_EMULATOR, help="Emulator samples per panel")
    p.add_argument("--relative", action="store_true", help="Plot (end - beg) / beg instead of end - beg")
    args = p.parse_args()

    sites = args.sites or all_sites()
    key = load_key()
    ncpu = len(os.sched_getaffinity(0))
    site_fits = {}
    with Pool(max(1, min(10, ncpu))) as pool:
        for site in sites:
            fits = site_pft_fits(site, args.suffix, key, pool, args.n_emulator, args.relative)
            if fits is not None:
                site_fits[site] = fits
    for pft in args.pfts:
        present = {s: f for s, f in site_fits.items() if not f[pft].get("absent")}
        if not present:
            print(f"PFT {pft}: absent at all sites, no figure", flush=True)
            continue
        plot_pft(pft, present, args.suffix, args.relative, args.outdir, args.n_emulator)


if __name__ == "__main__":
    main()
