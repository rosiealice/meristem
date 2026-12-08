"""Size structure of vegetation carbon per PFT at the end of the baseline runs.

Reads FATES_VEGC_SZPF (kg C m-2) from the last January h0a file of each member.
The variable is PFT-major: index = (pft - 1) * n_size_classes + size_class.

For each site, one figure with a column per PFT present. Rows are ensemble members,
sorted by PFT carbon (largest at top), and columns are diameter classes. Colour is
the fraction of that PFT's carbon in each class, so a parameter change that shifts
carbon between size classes shows up as a change in the row pattern.
"""
import argparse
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from plot_ppe_timeseries import find_members, load_key  # noqa: E402

PARAMS = ["fates_mort_ip_size_senescence", "fates_mort_bmort", "fates_mort_r_size_senescence"]

SITES = ["Hyytiala", "Hurdal", "Niwot_Ridge", "Harvard", "Kennedy", "Changbaishan"]
JAN = re.compile(r"\.\d{4}-01(-\d{5})?\.nc$")


def last_january(files):
    """Return (year, SZPF array shaped (n_pft, n_size)) from the latest January file."""
    f = [x for x in files if JAN.search(x)][-1]
    year = re.search(r"\.(\d{4})-01", f).group(1)
    with netCDF4.Dataset(f) as d:
        szpf = np.asarray(d["FATES_VEGC_SZPF"][0, :, 0], dtype=float)
        n_size = len(d["fates_levscls"])
    return year, szpf.reshape(-1, n_size)


def size_labels(site_file_lower_bounds):
    lb = site_file_lower_bounds
    labels = [f"{int(lb[i])}-{int(lb[i + 1])}" for i in range(len(lb) - 1)]
    return labels + [f"{int(lb[-1])}+"]


def read_site(site):
    """Return ({member: (year, szpf)}, size class lower bounds in cm)."""
    members = find_members(site, "h0a", (2000, 2199))
    data = {}
    lower = None
    for m, files in sorted(members.items()):
        if not any(JAN.search(f) for f in files):
            continue
        year, szpf = last_january(files)
        data[m] = (year, szpf)
        if lower is None:
            with netCDF4.Dataset([x for x in files if JAN.search(x)][-1]) as d:
                lower = np.asarray(d["fates_levscls"][:], dtype=float)
    return data, lower


def plot_site(site, outdir):
    data, lower = read_site(site)
    if not data:
        print(f"{site}: no January h0a files found, skipping")
        return
    labels = size_labels(lower)
    n_pft = next(iter(data.values()))[1].shape[0]
    total_by_pft = np.sum([s.sum(axis=1) for _, s in data.values()], axis=0)
    pfts = [p for p in range(n_pft) if total_by_pft[p] > 0]
    year = next(iter(data.values()))[0]

    fig, axes = plt.subplots(
        1, len(pfts), figsize=(2.6 * len(pfts) + 1.5, 0.35 * len(data) + 2.2),
        squeeze=False, sharey=True,
    )
    for ax, p in zip(axes[0], pfts):
        rows, ylabels, totals = [], [], []
        for m, (_, s) in data.items():
            tot = s[p].sum()
            rows.append(s[p] / tot if tot > 0 else np.full(s.shape[1], np.nan))
            ylabels.append(m)
            totals.append(tot)
        order = np.argsort(totals)[::-1]
        frac = np.array(rows)[order]
        ylabels = [f"{ylabels[i]} ({totals[i]:.3g})" for i in order]
        im = ax.imshow(np.ma.masked_invalid(frac), aspect="auto", cmap="viridis",
                       vmin=0, vmax=1, interpolation="nearest")
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels, rotation=90, fontsize=7)
        ax.set_yticks(range(len(ylabels)))
        ax.set_yticklabels(ylabels, fontsize=7)
        ax.set_title(f"PFT {p + 1}", fontsize=10)
        ax.set_xlabel("diameter class (cm)", fontsize=8)
    axes[0][0].set_ylabel("member (PFT carbon, kg C m-2)", fontsize=8)
    fig.colorbar(im, ax=axes[0].tolist(), label="fraction of PFT carbon", shrink=0.8)
    fig.suptitle(f"{site}: size structure of vegetation carbon, January {year}", fontsize=11)
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"szpf_{site}.png")
    fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"{site}: {len(data)} members, PFTs {[p + 1 for p in pfts]} -> {out}")


def spearman(x, y):
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan
    return float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])


def plot_corr_site(site, outdir, key):
    """Spearman correlation of each parameter with each size class's share of PFT carbon."""
    data, lower = read_site(site)
    if not data:
        return
    labels = size_labels(lower)
    names = list(data)
    n_pft = next(iter(data.values()))[1].shape[0]
    total_by_pft = np.sum([s.sum(axis=1) for _, s in data.values()], axis=0)
    pfts = [p for p in range(n_pft) if total_by_pft[p] > 0]
    year = next(iter(data.values()))[0]
    X = np.array([[float(key[m][p]) for p in PARAMS] for m in names])

    fig, axes = plt.subplots(1, len(pfts), figsize=(2.9 * len(pfts) + 1.5, 0.6 * len(PARAMS) + 2.2),
                             squeeze=False, sharey=True)
    for ax, p in zip(axes[0], pfts):
        frac = np.array([data[m][1][p] / max(data[m][1][p].sum(), 1e-30) for m in names])
        corr = np.array([[spearman(X[:, i], frac[:, c]) for c in range(frac.shape[1])]
                         for i in range(len(PARAMS))])
        im = ax.imshow(np.ma.masked_invalid(corr), aspect="auto", cmap="RdBu_r", vmin=-1, vmax=1)
        for i in range(corr.shape[0]):
            for c in range(corr.shape[1]):
                if np.isfinite(corr[i, c]) and abs(corr[i, c]) >= 0.5:
                    ax.text(c, i, f"{corr[i, c]:.1f}", ha="center", va="center", fontsize=6)
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels, rotation=90, fontsize=7)
        ax.set_yticks(range(len(PARAMS)))
        ax.set_yticklabels(PARAMS, fontsize=7)
        ax.set_title(f"PFT {p + 1}", fontsize=10)
        ax.set_xlabel("diameter class (cm)", fontsize=8)
    fig.colorbar(im, ax=axes[0].tolist(), label="Spearman rho (n=10 members)", shrink=0.8)
    fig.suptitle(f"{site}: parameter vs size-class share of PFT carbon, January {year}", fontsize=11)
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"szpf_corr_{site}.png")
    fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"{site}: correlation figure -> {out}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sites", nargs="+", default=SITES)
    p.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    args = p.parse_args()
    key = load_key()
    for site in args.sites:
        plot_site(site, args.outdir)
        plot_corr_site(site, args.outdir, key)


if __name__ == "__main__":
    main()
