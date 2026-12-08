"""Scatter end-of-run FATES_VEGC for the seed PPE against the seed parameters.

By default, end values use the mean of January 2038-2049 from the per-site
NPZ caches created by plot_seed_vegc.py. With --archive, they use the latest
12 consecutive archived months common to all members at each site.
"""

import argparse
import csv
import os
import re
from multiprocessing import Pool

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4
import numpy as np
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, RBF, WhiteKernel
from sklearn.metrics import r2_score
from sklearn.model_selection import LeaveOneOut, cross_val_predict

from plot_ppe_timeseries import ARCHIVE, PPEDIR

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(HERE)
PARAMS = [
    "fates_recruit_init_density",
    "fates_recruit_seed_germination_rate",
    "d2ca",
]
N_EMULATOR = 2000
SEED = 0


def load_key():
    path = os.path.join(EXP, "params", "ensemble_seed", "ngc_seed_key.csv")
    with open(path, newline="") as fh:
        return {row["ensemble"]: row for row in csv.DictReader(fh)}


def load_cache(site, cache_dir):
    path = os.path.join(cache_dir, f"{site}_ngc_seed_ninst_2000_2049.npz")
    if not os.path.isfile(path):
        return None
    with np.load(path, allow_pickle=False) as saved:
        names = saved["members"].tolist()
        values = saved["values"]
    if values.shape != (len(names), 50) or not np.isfinite(values).all():
        raise ValueError(f"{path}: invalid cached seed VEGC values")
    return names, np.mean(values[:, -12:], axis=1)


def monthly_mean(paths):
    values = []
    for path in paths:
        before = os.stat(path)
        with netCDF4.Dataset(path) as ds:
            data = ds["FATES_VEGC"][:]
            if data.size != 1 or np.ma.is_masked(data) or not np.isfinite(data).all():
                raise ValueError(f"{path}: expected one finite FATES_VEGC value")
            values.append(float(data.item()))
        after = os.stat(path)
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise RuntimeError(f"{path}: archived file changed while reading; retry")
    return float(np.mean(values))


def load_archive(site, pool):
    case = f"{site}_ngc_seed_ninst"
    hist = os.path.join(ARCHIVE, case, "lnd", "hist")
    map_path = os.path.join(PPEDIR, case, "member_map.txt")
    with open(map_path) as fh:
        members = [line.split() for line in fh if line.strip()]
    if (len(members) != 10 or any(len(row) != 2 for row in members)
            or len({row[0] for row in members}) != 10):
        raise ValueError(f"{map_path}: expected 10 distinct instances")
    members = sorted((os.path.splitext(os.path.basename(paramfile))[0], inst)
                     for inst, paramfile in members)
    if len({name for name, _ in members}) != len(members):
        raise ValueError(f"{map_path}: duplicate member names")

    pattern = re.compile(re.escape(case) + r"\.clm2_(\d{4})\.h0a\.(\d{4})-(\d{2})\.nc$")
    files = {inst: {} for _, inst in members}
    with os.scandir(hist) as entries:
        for entry in entries:
            match = pattern.fullmatch(entry.name)
            if match and match[1] in files and entry.is_file():
                year, month = int(match[2]), int(match[3])
                if not 1 <= month <= 12:
                    raise ValueError(f"{entry.path}: invalid month")
                files[match[1]][year * 12 + month - 1] = entry.path
    common = set.intersection(*(set(files[inst]) for _, inst in members))
    for end in sorted(common, reverse=True):
        months = range(end - 11, end + 1)
        if all(month in common for month in months):
            break
    else:
        raise ValueError(f"{case}: no 12 consecutive archived months common to all members")
    if any(max(files[inst], default=-1) != end for _, inst in members):
        print(f"{site}: some members have later or incomplete output; using common window", flush=True)
    paths = [[files[inst][month] for month in months] for _, inst in members]
    values = np.array(list(pool.imap(monthly_mean, paths)))
    start = end - 11
    window = f"{start // 12:04d}-{start % 12 + 1:02d} to {end // 12:04d}-{end % 12 + 1:02d}"
    return [name for name, _ in members], values, window


def emulate(X, y, n_samples):
    kernel = (
        ConstantKernel(1.0, (1e-2, 1e2))
        * RBF(length_scale=[0.5] * X.shape[1], length_scale_bounds=(0.3, 10.0))
        + WhiteKernel(noise_level=0.05, noise_level_bounds=(1e-2, 1.0))
    )
    gp = GaussianProcessRegressor(
        kernel=kernel,
        normalize_y=True,
        n_restarts_optimizer=10,
        random_state=SEED,
    )
    gp.fit(X, y)
    fixed = GaussianProcessRegressor(kernel=gp.kernel_, normalize_y=True, optimizer=None)
    loo_pred = cross_val_predict(fixed, X, y, cv=LeaveOneOut())
    loo_r2 = float(r2_score(y, loo_pred))
    rng = np.random.default_rng(SEED)
    Xs = rng.uniform(0.0, 1.0, size=(n_samples, X.shape[1]))
    return Xs, gp.predict(Xs), loo_r2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", nargs="+", default=None)
    parser.add_argument("--cache-dir", default=os.path.join(HERE, "cache", "vegc"))
    parser.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    parser.add_argument("--n-emulator", type=int, default=N_EMULATOR)
    parser.add_argument("--archive", action="store_true",
                        help="Use the latest 12 complete archived months instead of January caches")
    args = parser.parse_args()

    key = load_key()
    cached_sites = {}
    windows = {}
    names_ref = None
    suffix = "_ngc_seed_ninst"
    if args.archive:
        available_sites = sorted(entry.name[:-len(suffix)] for entry in os.scandir(ARCHIVE)
                                 if entry.name.endswith(suffix)
                                 and entry.is_dir()
                                 and os.path.isdir(os.path.join(entry.path, "lnd", "hist")))
    else:
        cache_suffix = suffix + "_2000_2049.npz"
        available_sites = sorted(name[:-len(cache_suffix)] for name in os.listdir(args.cache_dir)
                                 if name.endswith(cache_suffix))
    if args.sites:
        unknown = set(args.sites) - set(available_sites)
        if unknown:
            parser.error(f"no {'seed archive' if args.archive else 'seed cache'} found for: "
                         f"{', '.join(sorted(unknown))}")
        sites = args.sites
    else:
        sites = available_sites
    if not sites:
        raise ValueError("no seed ensemble data found")

    ncpu = len(os.sched_getaffinity(0))
    with Pool(min(10, ncpu)) as pool:
        for site in sites:
            if args.archive:
                names, vegc, windows[site] = load_archive(site, pool)
            else:
                names, vegc = load_cache(site, args.cache_dir)
                windows[site] = "January 2038-2049"
            if names_ref is None:
                names_ref = names
            elif names != names_ref:
                raise ValueError(f"{site}: member order differs from the other seed ensembles")
            cached_sites[site] = vegc

    fits = {}
    for site in sites:
        vegc = cached_sites[site]
        X = np.array([[float(key[name][param]) for param in PARAMS] for name in names_ref])
        Xs, ys, loo_r2 = emulate(X, vegc, args.n_emulator)
        fits[site] = dict(X=X, vegc=vegc, Xs=Xs, ys=ys, loo_r2=loo_r2)
        print(f"{site}: mean {windows[site]}, LOO R2 {loo_r2:.2f}", flush=True)

    fig, axes = plt.subplots(
        len(PARAMS),
        len(sites),
        figsize=(3.2 * len(sites), 9),
        sharey=True,
        squeeze=False,
    )
    for j, site in enumerate(sites):
        fit = fits[site]
        for i, param in enumerate(PARAMS):
            ax = axes[i, j]
            ax.scatter(
                fit["Xs"][:, i],
                fit["ys"],
                s=2,
                color="0.6",
                alpha=0.5,
                zorder=1,
                label=f"emulator ({args.n_emulator} samples)",
            )
            ax.scatter(fit["X"][:, i], fit["vegc"], s=30, zorder=2, label="members")
            ax.set_xlim(0, 1)
            ax.set_xticks([0, 0.5, 1])
            ax.set_xlabel(f"{param}\nLatin-hypercube fraction (0-1)", fontsize=8)
            ax.grid(alpha=0.3)
            ax.set_title(f"{site} ({windows[site]})\n"
                         f"({len(names_ref)} members, LOO R2 {fit['loo_r2']:.2f})" if i == 0 else "")
    for i in range(len(PARAMS)):
        axes[i, 0].set_ylabel("FATES_VEGC end [kg C m-2]", fontsize=8)
    axes[0, 0].legend(fontsize=7)
    description = "latest common 12 archived months" if args.archive else "cached January snapshots"
    fig.suptitle(f"FATES_VEGC vs seed PPE parameters, {description}")
    fig.tight_layout()

    os.makedirs(args.outdir, exist_ok=True)
    output_name = ("scatter_all_seed_h0a_VEGC_end_archive.png" if args.archive
                   else "scatter_all_seed_h0a_VEGC_end.png")
    out = os.path.join(args.outdir, output_name)
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"saved {out}", flush=True)


if __name__ == "__main__":
    main()
