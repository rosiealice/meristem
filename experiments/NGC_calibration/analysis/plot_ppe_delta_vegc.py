"""Change in FATES_VEGC over a run against each PPE parameter multiplier.

delta = mean FATES_VEGC over the final END_WINDOW months minus the mean over the first
END_WINDOW months of the output. Same layout as plot_ppe_scatter.py: PFT bar row, then one row per
parameter, columns are sites. Writes scatter_all_<tape>_dVEGC<suffix>.png.

--suffix selects a variant ensemble, e.g. "_co2x2_cont". Its start is the first 12 months of the
variant output, which is the restart the run actually began from.

Usage:
    python plot_ppe_delta_vegc.py [--sites Harvard ...] [--tape h0a] [--suffix _co2x2_cont]
"""
import argparse
import os
from functools import partial
from multiprocessing import Pool

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_ppe_scatter import (END_WINDOW, N_EMULATOR, PARAMS, TARGET, draw_column,
                              draw_pft_bar, emulate, end_pft_fractions, site_label)
from plot_ppe_timeseries import HERE, all_sites, find_members, load_key, read_member


def delta_vegc(files, relative=False):
    """Mean FATES_VEGC over the final END_WINDOW months minus the first END_WINDOW months.

    With relative=True, the difference is divided by the start value: (end - beg) / beg.
    """
    start = read_member(files[:END_WINDOW])[1][TARGET][0]
    end = read_member(files[-END_WINDOW:])[1][TARGET][0]
    beg_mean = float(np.mean(start[:END_WINDOW]))
    diff = float(np.mean(end[-END_WINDOW:])) - beg_mean
    return diff / beg_mean if relative else diff


def site_delta_fit(site, tape, suffix, key, pool, n_emulator, relative):
    members = find_members(site, tape, None, suffix)
    names = sorted(m for m in members if m in key)
    if not names:
        print(f"{site}: no members matched the key for suffix '{suffix}'", flush=True)
        return None
    print(f"{site}: reading {len(names)} members", flush=True)
    delta = np.array(list(pool.imap(partial(delta_vegc, relative=relative), [members[m] for m in names])))
    X = np.array([[float(key[m][p]) for p in PARAMS] for m in names])
    pft = np.mean(list(pool.imap(end_pft_fractions, [members[m] for m in names])), axis=0)
    Xs, ys, gp, loo_r2 = emulate(X, delta, n_emulator)
    print(f"{site}: emulator kernel {gp.kernel_}, LOO R2 {loo_r2:.2f}", flush=True)
    return {"names": names, "X": X, "vegc": delta, "Xs": Xs, "ys": ys, "pft": pft, "loo_r2": loo_r2}


def plot_all(sites, tape, suffix, key, outdir, pool, n_emulator, relative):
    fits = {}
    for site in sites:
        fit = site_delta_fit(site, tape, suffix, key, pool, n_emulator, relative)
        if fit is not None:
            fits[site] = fit

    nrow = len(PARAMS) + 1
    fig, axes = plt.subplots(nrow, len(sites), figsize=(3.0 * len(sites), 3.0 * len(PARAMS) + 1.0),
                             gridspec_kw={"height_ratios": [0.7] + [3.0] * len(PARAMS)},
                             squeeze=False)
    for ax in axes[2:].ravel().tolist() + axes[1, 1:].tolist():
        ax.sharey(axes[1, 0])
    for j, site in enumerate(sites):
        col = axes[:, j]
        if site not in fits:
            for ax in col:
                ax.text(0.5, 0.5, "not finished", ha="center", va="center", transform=ax.transAxes)
                ax.set_xticks([])
                ax.set_yticks([])
            col[0].set_title(site_label(site))
            continue
        draw_pft_bar(col[0], fits[site]["pft"])
        col[0].set_title(f"{site_label(site)}\n({len(fits[site]['names'])} members, LOO R2 {fits[site]['loo_r2']:.2f})")
        draw_column(col[1:], fits[site], n_emulator)
    unit = "(end - beg) / beg" if relative else "end - beg [kg C m-2]"
    for i in range(len(PARAMS)):
        axes[i + 1, 0].set_ylabel(f"{TARGET} {unit}\n{PARAMS[i]}", fontsize=8)
    axes[1, 0].legend(fontsize=7)
    run = suffix.lstrip("_") or "baseline"
    fig.suptitle(f"Change in {TARGET} (last 12 months vs first 12 months), {run}, all sites")
    fig.tight_layout()

    os.makedirs(outdir, exist_ok=True)
    tag = "relDVEGC" if relative else "dVEGC"
    out = os.path.join(outdir, f"scatter_all_{tape}_{tag}{suffix}.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"saved {out}", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sites", nargs="+", default=None, help="Sites to plot (default: all sites)")
    p.add_argument("--tape", default="h0a")
    p.add_argument("--suffix", default="", help="Variant case suffix, e.g. _co2x2_cont")
    p.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    p.add_argument("--n-emulator", type=int, default=N_EMULATOR, help="Emulator samples per site")
    p.add_argument("--relative", action="store_true", help="Plot (end - beg) / beg instead of end - beg")
    args = p.parse_args()

    sites = args.sites or all_sites()
    print("sites:", ", ".join(sites), flush=True)
    key = load_key()
    ncpu = len(os.sched_getaffinity(0))
    with Pool(max(1, min(10, ncpu))) as pool:
        plot_all(sites, args.tape, args.suffix, key, args.outdir, pool, args.n_emulator, args.relative)


if __name__ == "__main__":
    main()
