"""Space-for-time Chapman-Richards fit of AGB against forest age (O'Sullivan et al. 2024 style).

Pairs GAMI v3.1 forest age (ensemble median, 2010) with ESA CCI Biomass v6.0 AGB (2010)
on 1-degree tiles in a window around each site in sites.csv, bins pixels by age, and fits
B(t) = A (1 - exp(-k t))^p to the binned medians for each site.

Usage: python fit_global_regrowth.py [--out DIR]
"""
import argparse
import os
import time

import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import curve_fit

GAMI_URL = "https://s3.gfz.de/dog.atlaseo-glm.eo-gridded-data/collections/GAMI/GAMI_v3.1.zarr"
CCI_URL = "https://s3.gfz.de/dog.atlaseo-glm.eo-gridded-data/collections/CCI_BIOMASS/CCI_BIOMASS_v6.0.zarr"
SITES_CSV = os.path.join(os.path.dirname(__file__), "..", "sites.csv")
WINDOW_HALF_WIDTH = 2  # degrees either side of each site
CARBON_FRACTION = 0.47  # dry biomass to carbon, as in O'Sullivan et al. (2024)
MIN_COUNT = 10  # minimum pixels per age class
AGE_MAX = 300  # ages at or above this are treated as the old-growth cap


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def chapman_richards(t, a, k, p):
    return a * (1.0 - np.exp(-k * t)) ** p


def chapman_richards_rate(t, a, k, p):
    return a * k * p * np.exp(-k * t) * (1.0 - np.exp(-k * t)) ** (p - 1.0)


def read_tile(gami, cci, lat0, lon0):
    """Return a DataFrame of forest pixel pairs (age, agb) for the 1-degree tile at (lat0, lon0)."""
    lat_sl = slice(lat0 + 1 - 0.0005, lat0 + 0.0005)  # latitude is descending
    lon_sl = slice(lon0 + 0.0005, lon0 + 1 - 0.0005)
    age = gami["forest_age"].sel(latitude=lat_sl, longitude=lon_sl, time="2010-01-01").load()
    agb = cci["aboveground_biomass"].sel(latitude=lat_sl, longitude=lon_sl, time="2010-01-01").load()
    age = age.where(age > 0).median("members", skipna=True)
    agb = agb.where(agb > 0)
    df = pd.DataFrame({"age": age.values.ravel(), "agb": agb.values.ravel()}).dropna()
    df = df[(df["age"] > 0) & (df["age"] < AGE_MAX)]
    return df


def bin_pixels(df):
    binned = (
        df.assign(age_bin=df["age"].round().astype(int))
        .groupby("age_bin")["agb"]
        .agg(median="median", count="count", q25=lambda x: x.quantile(0.25), q75=lambda x: x.quantile(0.75))
        .reset_index()
    )
    return binned[binned["count"] >= MIN_COUNT]


def fit_curve(df):
    binned = bin_pixels(df)
    if len(binned) < 10:
        return None, binned
    p0 = [np.percentile(binned["median"], 95), 0.03, 1.2]
    bounds = ([1.0, 1e-4, 0.1], [500.0, 1.0, 10.0])  # 500 Mg/ha caps A at the global AGB maximum
    popt, pcov = curve_fit(
        chapman_richards,
        binned["age_bin"].values,
        binned["median"].values,
        p0=p0,
        bounds=bounds,
        sigma=1.0 / np.sqrt(binned["count"].values),
        maxfev=10000,
    )
    perr = np.sqrt(np.diag(pcov))
    return (popt, perr), binned


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "figures"))
    ap.add_argument("--from-pixels", help="Reuse an existing regrowth_pixels.csv instead of reading GAMI/CCI")
    ap.add_argument("--sites-csv", default=SITES_CSV, help="CSV with site,lat,lon columns")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    if args.from_pixels:
        log(f"loading pixels from {args.from_pixels}")
        pixels = pd.read_csv(args.from_pixels)
    else:
        pixels = read_site_pixels(args.out, args.sites_csv)
    log(f"total forest pixel pairs: {len(pixels)}")

    rows = []
    for name, df in pixels.groupby("site"):
        result, binned = fit_curve(df)
        if result is None:
            log(f"{name}: too few age classes to fit")
            continue
        (a, k, p), (ea, ek, ep) = result
        log(f"{name}: A={a:.1f} k={k:.4f} p={p:.3f} Mg/ha (n={len(df)})")
        rows.append(dict(group=name, A_Mg_ha=a, k=k, p=p, A_err=ea, k_err=ek, p_err=ep, n_pixels=len(df)))
        binned.assign(group=name).to_csv(os.path.join(args.out, f"regrowth_binned_{name}.csv"), index=False)
    pd.DataFrame(rows).to_csv(os.path.join(args.out, "regrowth_fits.csv"), index=False)
    log("done")


def read_site_pixels(out, sites_csv=SITES_CSV):
    sites = pd.read_csv(sites_csv, skipinitialspace=True)
    log("opening GAMI v3.1")
    gami = xr.open_zarr(GAMI_URL, consolidated=True)
    log("opening CCI Biomass v6.0")
    cci = xr.open_zarr(CCI_URL, consolidated=True)

    frames = []
    for _, s in sites.iterrows():
        lat0 = int(np.floor(s["lat"] - WINDOW_HALF_WIDTH))
        lon0 = int(np.floor(s["lon"] - WINDOW_HALF_WIDTH))
        t0 = time.time()
        pts = []
        for dlat in range(2 * WINDOW_HALF_WIDTH):
            for dlon in range(2 * WINDOW_HALF_WIDTH):
                pts.append(read_tile(gami, cci, lat0 + dlat, lon0 + dlon))
        df = pd.concat(pts, ignore_index=True)
        log(f"{s['site']}: {len(df)} forest pixels in {time.time() - t0:.1f}s")
        df["site"] = s["site"]
        frames.append(df)

    pixels = pd.concat(frames, ignore_index=True)
    pixels["agc_kg_m2"] = pixels["agb"] * 0.1 * CARBON_FRACTION
    pixels.to_csv(os.path.join(out, "regrowth_pixels.csv"), index=False)
    return pixels


if __name__ == "__main__":
    main()
