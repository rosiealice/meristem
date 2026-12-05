"""Scatter FATES_VEGC at the end of the run against each PPE parameter multiplier.

Rows are the parameters in PARAMS, columns are the sites in sites.csv, written to one figure
(scatter_all_<tape>_VEGC_end.png). Sites without full output get a "not finished" column.
End-of-run VEGC is the mean over the final 12 monthly values, cached per member.
A Gaussian process emulator is fitted per site to the members (inputs: the three multipliers,
output: end-of-run VEGC). N_EMULATOR points drawn uniformly from the unit hypercube are predicted
by the emulator and overlaid as small grey dots. The top row shows the mean end-of-run PFT patch-area
fractions (FATES_NOCOMP_PATCHAREA_PF, normalised to sum to 1) over the members. --per-site also writes
one figure per site.

Usage:
    python plot_ppe_scatter.py [--sites Harvard ...] [--tape h0a] [--outdir figures] [--n-emulator 2000] [--per-site]
"""
import argparse
import csv
import os
from multiprocessing import Pool

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4
import numpy as np
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, ConstantKernel, WhiteKernel
from sklearn.metrics import r2_score
from sklearn.model_selection import LeaveOneOut, cross_val_predict

from plot_ppe_timeseries import HERE, all_sites, find_members, load_key, read_member

PARAMS = ["fates_mort_ip_size_senescence", "fates_mort_bmort", "fates_mort_r_size_senescence"]
# Scale factor range applied to the default value (multiplier 0 -> lo, 1 -> hi). Derived by fitting the
# member JSON values against the default parameter file and the key multipliers.
PARAM_RANGES = {
    "fates_mort_ip_size_senescence": (0.75, 1.25),
    "fates_mort_bmort": (0.5, 1.5),
    "fates_mort_r_size_senescence": (0.75, 1.25),
}
TARGET = "FATES_VEGC"
PFT_VAR = "FATES_NOCOMP_PATCHAREA_PF"
PFT_COLORS = [plt.get_cmap("tab20")(k % 20) for k in range(15)]
END_WINDOW = 12
N_EMULATOR = 2000
EMULATOR_SEED = 0
CACHE_DIR = os.path.join(HERE, "cache")


def site_label(site):
    """Site name with its latitude and longitude from sites.csv, e.g. 'Hyytiala (61.85N, 24.29E)'."""
    with open(os.path.join(HERE, "..", "sites.csv")) as fh:
        for r in csv.DictReader(fh):
            if r["site"].strip() == site:
                lat, lon = float(r["lat"]), float(r["lon"])
                ns = "N" if lat >= 0 else "S"
                ew = "E" if lon >= 0 else "W"
                return f"{site} ({abs(lat):g}{ns}, {abs(lon):g}{ew})"
    return site


def end_vegc(files):
    """Mean FATES_VEGC over the final END_WINDOW months, opening only those files."""
    _, data = read_member(files[-END_WINDOW:])
    vals, _ = data[TARGET]
    return float(np.mean(vals[-END_WINDOW:]))


def end_pft_fractions(files):
    """PFT patch-area fractions in the last monthly file, normalised to sum to 1."""
    with netCDF4.Dataset(files[-1]) as d:
        raw = np.asarray(d.variables[PFT_VAR][-1, :, 0], dtype=float)
    return raw / raw.sum()


def emulate(X, y, n_samples):
    """Fit a GP to the members and predict at n_samples uniform points in the unit hypercube.

    Length scales and noise are bounded so the fit cannot interpolate the members exactly or switch
    a parameter off. Returns the leave-one-out R2 as well, to show how far the emulator can be trusted.
    """
    kernel = ConstantKernel(1.0, (1e-2, 1e2)) \
        * RBF(length_scale=[0.5] * X.shape[1], length_scale_bounds=(0.3, 10.0)) \
        + WhiteKernel(noise_level=0.05, noise_level_bounds=(1e-2, 1.0))
    gp = GaussianProcessRegressor(kernel=kernel, normalize_y=True, n_restarts_optimizer=10,
                                  random_state=EMULATOR_SEED)
    gp.fit(X, y)
    fixed = GaussianProcessRegressor(kernel=gp.kernel_, normalize_y=True, optimizer=None)
    loo_pred = cross_val_predict(fixed, X, y, cv=LeaveOneOut())
    loo_r2 = float(r2_score(y, loo_pred))
    rng = np.random.default_rng(EMULATOR_SEED)
    Xs = rng.uniform(0.0, 1.0, size=(n_samples, X.shape[1]))
    return Xs, gp.predict(Xs), gp, loo_r2


def cached_end_vegc(site, tape, members, names, pool, cache_dir, refresh):
    """End-of-run VEGC per member, read from a per-site CSV cache when it covers all members."""
    path = os.path.join(cache_dir, f"{site}_{tape}_VEGC_end.csv")
    if os.path.exists(path) and not refresh:
        cached = {}
        with open(path) as f:
            next(f)
            for line in f:
                m, v = line.strip().split(",")
                cached[m] = float(v)
        if all(m in cached for m in names):
            print(f"{site}: using cached end-of-run VEGC from {path}", flush=True)
            return np.array([cached[m] for m in names])

    print(f"{site}: reading {len(names)} members", flush=True)
    vals = []
    for i, v in enumerate(pool.imap(end_vegc, [members[m] for m in names]), 1):
        vals.append(v)
        print(f"{site}:   member {i}/{len(names)} {names[i - 1]} done", flush=True)
    os.makedirs(cache_dir, exist_ok=True)
    with open(path, "w") as f:
        f.write("member,vegc\n")
        for m, v in zip(names, vals):
            f.write(f"{m},{v!r}\n")
    print(f"{site}: cached to {path}", flush=True)
    return np.array(vals)


def draw_column(axes, fit, n_emulator):
    """Draw one site's emulator samples and members into a column of len(PARAMS) axes.

    x values are converted from the unit-hypercube multipliers to the scale factor applied to the
    default parameter value, using PARAM_RANGES.
    """
    for i, (ax, param) in enumerate(zip(axes, PARAMS)):
        lo, hi = PARAM_RANGES[param]
        ax.scatter(lo + fit["Xs"][:, i] * (hi - lo), fit["ys"], s=2, color="0.6", alpha=0.5, zorder=1,
                   label=f"emulator ({n_emulator} samples)")
        ax.scatter(lo + fit["X"][:, i] * (hi - lo), fit["vegc"], s=30, zorder=2, label="members")
        ax.set_xlabel(f"{param}\nscale factor on default ({lo:g}-{hi:g})", fontsize=8)
        ax.set_xlim(lo, hi)
        ax.set_xticks([lo, 1.0, hi])
        ax.set_xticklabels([f"{lo:g}", "1", f"{hi:g}"])
        ax.grid(alpha=0.3)


def site_fit(site, tape, key, pool, n_emulator, cache_dir, refresh):
    members = find_members(site, tape, None)
    names = sorted(m for m in members if m in key)
    if not names:
        print(f"{site}: no members matched the key")
        return None
    vegc = cached_end_vegc(site, tape, members, names, pool, cache_dir, refresh)
    X = np.array([[float(key[m][p]) for p in PARAMS] for m in names])
    pft = np.mean(list(pool.imap(end_pft_fractions, [members[m] for m in names])), axis=0)

    print(f"{site}: fitting GP emulator", flush=True)
    Xs, ys, gp, loo_r2 = emulate(X, vegc, n_emulator)
    print(f"{site}: emulator kernel {gp.kernel_}, LOO R2 {loo_r2:.2f}", flush=True)
    print(f"{site}: predicted {n_emulator} emulator samples", flush=True)
    return {"names": names, "X": X, "vegc": vegc, "Xs": Xs, "ys": ys, "pft": pft, "loo_r2": loo_r2}


def plot_site(site, tape, key, outdir, pool, n_emulator, cache_dir, refresh):
    fit = site_fit(site, tape, key, pool, n_emulator, cache_dir, refresh)
    if fit is None:
        return
    n = len(fit["names"])
    fig, axes = plt.subplots(1, len(PARAMS), figsize=(4.2 * len(PARAMS), 4), sharey=True)
    draw_column(axes, fit, n_emulator)
    axes[0].set_ylabel(f"{TARGET} end of run\n(mean of final 12 months) [kg C m-2]")
    axes[0].legend(fontsize=8)
    fig.suptitle(f"{site_label(site)}: end-of-run {TARGET} vs parameter ({n} members)")
    fig.tight_layout()

    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"scatter_{site}_{tape}_VEGC_end.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"{site}: saved {out}", flush=True)


def draw_pft_bar(ax, frac):
    """Horizontal stacked bar of PFT fractions; segments are coloured by PFT index (1-based label)."""
    left = 0.0
    for k, f in enumerate(frac):
        if f <= 0:
            continue
        ax.barh(0, f, left=left, height=1.0, color=PFT_COLORS[k], edgecolor="white", linewidth=0.5)
        if f >= 0.06:
            ax.text(left + f / 2, 0, str(k + 1), ha="center", va="center", fontsize=7)
        left += f
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.5, 0.5)
    ax.set_yticks([])
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "0.5", "1"], fontsize=7)
    ax.set_xlabel("PFT fraction (mean of members)", fontsize=7)


def plot_all(sites, tape, key, outdir, pool, n_emulator, cache_dir, refresh):
    """One figure: a PFT fraction bar row, then one row per parameter; columns are sites.

    Unfinished sites get a placeholder column.
    """
    fits = {}
    for site in sites:
        fit = site_fit(site, tape, key, pool, n_emulator, cache_dir, refresh)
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
    for i in range(len(PARAMS)):
        axes[i + 1, 0].set_ylabel(f"{TARGET} end [kg C m-2]\n{PARAMS[i]}", fontsize=8)
    axes[1, 0].legend(fontsize=7)
    fig.suptitle(f"End-of-run {TARGET} vs parameter multipliers, all sites")
    fig.tight_layout()

    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"scatter_all_{tape}_VEGC_end.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"saved {out}", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sites", nargs="+", default=None, help="Sites to plot (default: all complete sites)")
    p.add_argument("--tape", default="h0a")
    p.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    p.add_argument("--n-emulator", type=int, default=N_EMULATOR, help="Emulator samples per site")
    p.add_argument("--cache-dir", default=CACHE_DIR, help="Where per-member end-of-run VEGC is cached")
    p.add_argument("--refresh", action="store_true", help="Re-read the monthly files instead of the cache")
    p.add_argument("--per-site", action="store_true", help="Also write one figure per site")
    args = p.parse_args()

    sites = args.sites or all_sites()
    print("sites:", ", ".join(sites), flush=True)
    key = load_key()
    ncpu = len(os.sched_getaffinity(0))
    with Pool(max(1, min(10, ncpu))) as pool:
        plot_all(sites, args.tape, key, args.outdir, pool, args.n_emulator, args.cache_dir, args.refresh)
        if args.per_site:
            for site in sites:
                plot_site(site, args.tape, key, args.outdir, pool, args.n_emulator, args.cache_dir, args.refresh)


if __name__ == "__main__":
    main()
