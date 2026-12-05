"""Compare baseline FATES_VEGC with Xu et al. 1-degree Chapman-Richards biomass recovery curves.

Curve: AGB(t) = agbmax * (1 - exp(-b t))^c + d   [Mg ha-1], from the Xu et al. code
(codepath/main/curvefit/fit/curvefitting_hum_CI.py, funtype 12).
Curve values are converted to kgC m-2 with CARBON_FRACTION (0.5) and 1 Mg ha-1 = 0.1 kg m-2.

Model: annual mean FATES_VEGC of the baseline members, with age = year - restart year, since
the runs start from a 2100 state and the curve is an age-since-disturbance curve. This is a
rough comparison only: the model's stand is not bare ground, and the Xu curves are tropical.

Usage: python compare_xu_recovery.py [--sites ...] [--start-year 2100]
"""

import argparse
import csv
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from plot_ppe_timeseries import find_members, read_member  # noqa: E402

ZARR = "https://s3.gfz.de/dog.atlaseo-glm.eo-gridded-data/collections/XU_RECOVERY_CURVES/XU_RECOVERY_CURVES_v1.0.zarr"
SITES_CSV = os.path.join(HERE, "..", "sites.csv")
CARBON_FRACTION = 0.5
MG_HA_TO_KGC_M2 = 0.1 * CARBON_FRACTION
TAPE = "h0a"
VAR = "FATES_VEGC"
AGES = np.arange(0, 151)


def load_sites():
    with open(SITES_CSV) as fh:
        return {r["site"]: (float(r["lat"]), float(r["lon"])) for r in csv.DictReader(fh)}


def curve_params(ds, lat, lon):
    """Nearest 1-degree cell parameters for every disturbance type; NaN where no data."""
    cell = ds.sel(latitude=lat, longitude=lon, method="nearest")
    return {str(t): {v: float(cell[v].sel(disturbance_type=t)) for v in ["agbmax", "b", "c", "d"]}
            for t in cell.disturbance_type.values}


def chapman_richards(p, age):
    """Curve in kgC m-2 at the given ages (years)."""
    agb = p["agbmax"] * (1.0 - np.exp(-p["b"] * age)) ** p["c"] + p["d"]
    return agb * MG_HA_TO_KGC_M2


def model_annual_vegc(site, suffix, start_year, end_year):
    """Return {member: (ages, annual mean VEGC)} with age = year - start_year."""
    members = find_members(site, TAPE, (start_year, end_year), suffix=suffix)
    out = {}
    for m, files in members.items():
        x, data = read_member(files)
        if VAR not in data:
            continue
        vals = data[VAR][0]
        years = np.floor(x).astype(int)
        ages, means = [], []
        for y in np.unique(years):
            ages.append(y - start_year)
            means.append(vals[years == y].mean())
        out[m] = (np.array(ages), np.array(means))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sites", nargs="+", default=None)
    p.add_argument("--suffix", default="", help="Variant case suffix, e.g. _co2x2_cont")
    p.add_argument("--start-year", type=int, default=2100)
    p.add_argument("--end-year", type=int, default=2199)
    p.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    args = p.parse_args()

    sites = load_sites()
    names = args.sites or list(sites)
    ds = xr.open_zarr(ZARR, consolidated=None)
    os.makedirs(args.outdir, exist_ok=True)

    fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharey=False)
    for ax, site in zip(axes.flat, names):
        lat, lon = sites[site]
        params = curve_params(ds, lat, lon)
        model = model_annual_vegc(site, args.suffix, args.start_year, args.end_year)
        if not model:
            print(f"{site}: no {TAPE} {VAR} found, skipping")
            ax.set_title(f"{site}: no model output")
            continue

        print(f"\n{site} ({lat:.2f}N, {lon:.2f}E), model members: {len(model)}")
        for t, pr in params.items():
            if np.isnan(pr["agbmax"]):
                print(f"  {t}: no data at this cell")
                continue
            c = chapman_richards(pr, AGES)
            ax.plot(AGES, c, label=f"Xu {t}")
            print(f"  {t}: curve at age 50 = {chapman_richards(pr, np.array([50.0]))[0]:.2f}, "
                  f"100 = {chapman_richards(pr, np.array([100.0]))[0]:.2f} kgC m-2")

        allv = np.concatenate([v for _, v in model.values()])
        for m, (ages, vals) in model.items():
            ax.plot(ages, vals, color="0.6", lw=0.8)
        ax.plot([], [], color="0.6", label="model members")
        print(f"  model VEGC: min {allv.min():.2f}, max {allv.max():.2f} kgC m-2")

        ax.set_title(site)
        ax.set_xlabel("age (years since restart)")
        ax.set_ylabel("VEGC / AGB (kgC m-2)")
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3)

    for ax in list(axes.flat)[len(names):]:
        ax.axis("off")
    fig.suptitle("Baseline FATES_VEGC vs Xu et al. recovery curves (Chapman-Richards, nearest 1 deg cell)")
    fig.tight_layout()
    out = os.path.join(args.outdir, f"compare_xu_recovery{args.suffix}.png")
    fig.savefig(out, dpi=150)
    print(f"\nsaved {out}")


if __name__ == "__main__":
    main()
