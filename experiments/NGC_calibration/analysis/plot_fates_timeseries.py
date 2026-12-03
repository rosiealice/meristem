"""Plot FATES_LAI, FATES_GPP and FATES_VEGC time series for a single-site run.

Usage:
    python plot_fates_timeseries.py [--dirs DIR ...] [--out FILE] [--tape h0a]
"""
import argparse
import glob
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import xarray as xr

DEFAULT_DIRS = [
    "/cluster/work/users/rosief/archive/Hyytiala_sp_fates_/lnd/hist",
    "/cluster/work/users/rosief/noresm/Hyytiala_sp_fates_/run",
]
VARIABLES = ["FATES_LAI", "FATES_GPP", "FATES_VEGC"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dirs", nargs="+", default=DEFAULT_DIRS, help="Directories with CLM history files (archive and/or run dir)")
    p.add_argument("--tape", default="h0a", help="History tape to read (h0a, h0, h1, ...)")
    p.add_argument("--out", default=None, help="Output PNG (default: next to this script)")
    args = p.parse_args()

    files = sorted(
        {f for d in args.dirs for f in glob.glob(os.path.join(d, f"*.clm2.{args.tape}.*.nc"))},
        key=os.path.basename,
    )
    if not files:
        raise SystemExit(f"No *.clm2.{args.tape}.*.nc files found in {args.dirs}")
    print(f"Reading {len(files)} files")

    parts = []
    for f in files:
        with xr.open_dataset(f, decode_times=True, use_cftime=True) as d:
            parts.append(d[[v for v in VARIABLES if v in d]].load())
    ds = xr.concat(parts, dim="time")
    missing = [v for v in VARIABLES if v not in ds]
    if missing:
        raise SystemExit(
            f"Missing {missing} in the history files. Add them to hist_fincl1 in user_nl_clm."
        )

    fig, axes = plt.subplots(len(VARIABLES), 1, figsize=(10, 3 * len(VARIABLES)), sharex=True)
    for ax, var in zip(axes, VARIABLES):
        da = ds[var].squeeze()
        da = da.load()
        years = [t.year + (t.dayofyr - 1) / 365.0 for t in da["time"].values]
        ax.plot(years, da.values, lw=0.8)
        ax.set_ylabel(f"{var}\n[{da.attrs.get('units', '')}]")
        ax.grid(alpha=0.3)
    axes[-1].set_xlabel("Time")
    fig.suptitle(os.path.basename(files[0]).split(".clm2")[0])
    fig.tight_layout()

    out = args.out or os.path.join(os.path.dirname(os.path.abspath(__file__)), "fates_timeseries.png")
    fig.savefig(out, dpi=150)
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
