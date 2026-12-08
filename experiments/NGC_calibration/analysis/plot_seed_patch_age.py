"""Plot seed PPE member 0001 patch-age biomass and site biomass growth.

Reads January h0a output from 2000 to 2049, one file per year. Age curves use
the lower bounds of FATES age classes; the thick line uses elapsed model time.
Per-PFT curves use the whole age-bin patch area, not PFT-specific patch area.
"""

import csv
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4
import numpy as np

from plot_ppe_timeseries import hist_dirs

HERE = os.path.dirname(os.path.abspath(__file__))
BIOMES = {
    "chinese": ["Xishuangbanna", "Bawangling", "Dinghushan", "Ailaoshan"],
    "eastern_us": ["Duke", "Ordway", "Talladega", "JonesCenter"],
    "boreal": ["Norunda", "CA-Obs", "Sodankyla", "Hyltemossa"],
}
YEARS = range(2000, 2050)


def read_site(site):
    case = f"{site}_ngc_seed_ninst"
    records = []
    for year in YEARS:
        filename = f"{case}.clm2_0001.h0a.{year}-01.nc"
        paths = [os.path.join(d, filename) for d in hist_dirs(case)]
        path = next((p for p in paths if os.path.isfile(p)), None)
        if path is None:
            records.append(None)
            continue
        with netCDF4.Dataset(path) as ds:
            total = float(ds["FATES_VEGC"][0, 0])
            biomass = np.ma.filled(ds["FATES_VEGC_APPF"][0, :, 0], np.nan)
            pft_map = np.asarray(ds["fates_pftmap_levagepft"][:], dtype=int)
            if not np.all(np.isfinite(biomass)) or np.any(pft_map < 1):
                raise ValueError(f"{path}: invalid APPF values or PFT map")
            pft_totals = np.bincount(pft_map, weights=biomass)
            if not np.isclose(pft_totals.sum(), total, rtol=1e-4, atol=1e-6):
                raise ValueError(f"{path}: APPF sum {pft_totals.sum()} != VEGC {total}")
            if year % 10 == 0:
                ages = np.asarray(ds["fates_levage"][:], dtype=float)
                area = np.ma.filled(ds["FATES_PATCHAREA_AP"][0, :, 0], np.nan)
                age_map = np.asarray(ds["fates_agmap_levagepft"][:], dtype=int) - 1
                if (not np.all(np.isfinite(area)) or np.any(age_map < 0)
                        or np.any(age_map >= len(ages))):
                    raise ValueError(f"{path}: invalid APPF values or age map")
                by_age = np.bincount(age_map, weights=biomass, minlength=len(ages))
                density = np.divide(by_age, area, out=np.full_like(by_age, np.nan),
                                    where=area > 0)
                pft_density = {}
                for pft in np.unique(pft_map):
                    mask = pft_map == pft
                    pft_age = np.bincount(age_map[mask], weights=biomass[mask],
                                          minlength=len(ages))
                    pft_density[pft] = np.divide(
                        pft_age, area, out=np.full_like(pft_age, np.nan), where=area > 0
                    )
                snapshot = (ages, density, pft_density)
            else:
                snapshot = None
            records.append((total, pft_totals, snapshot))
    if all(r is None for r in records):
        return None
    missing = [year for year, record in zip(YEARS, records) if record is None]
    if missing:
        raise FileNotFoundError(f"{site}: missing January files for {missing}")
    return records


def plot_pfts(biome, names, data, sites, colors, outdir):
    pfts = sorted({
        pft for records in data.values() if records is not None
        for _, totals, _ in records for pft, value in enumerate(totals)
        if pft > 0 and value > 1e-10
    })
    if not pfts:
        raise ValueError(f"{biome}: no nonzero PFT biomass found")
    fig, axes = plt.subplots(len(names), len(pfts), figsize=(3 * len(pfts), 10),
                             squeeze=False, sharex=True, sharey="col")
    for row, site in enumerate(names):
        lat, lon = sites[site]
        records = data[site]
        for col, pft in enumerate(pfts):
            ax = axes[row, col]
            ax.set_title(f"{site} ({lat:.2f}°, {lon:.2f}°) — PFT {pft}", fontsize=9)
            if records is None:
                ax.text(0.5, 0.5, "No seed run output", ha="center", va="center",
                        transform=ax.transAxes, fontsize=8)
                continue
            for color, year in zip(colors, range(2000, 2050, 10)):
                ages, _, density = records[year - 2000][2]
                if pft in density:
                    ax.plot(ages, density[pft], color=color, marker=".", linewidth=1,
                            label=f"January {year}")
            ax.plot(np.arange(50), [r[1][pft] if pft < len(r[1]) else 0 for r in records],
                    color="black", linewidth=2.5, label="Site PFT VEGC vs elapsed time")
            ax.grid(alpha=0.25)
            if row == len(names) - 1:
                ax.set_xlabel("Patch age / elapsed time (years)", fontsize=8)
            if col == 0:
                ax.set_ylabel("PFT carbon (kg C m$^{-2}$)")
    handles, labels = next(
        (ax.get_legend_handles_labels() for ax in axes.flat if ax.lines), ([], [])
    )
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=9)
    fig.suptitle(f"{biome.replace('_', ' ').title()} — seed PPE instance 0001\n"
                 "PFT contribution per total patch area; black: site PFT biomass")
    fig.tight_layout(rect=(0, 0.08, 1, 0.94))
    path = os.path.join(outdir, f"seed_vegc_patch_age_pft_{biome}_0001.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Saved {path}; PFTs {pfts}", flush=True)


def main():
    with open(os.path.join(HERE, "..", "sites_regrowth.csv"), newline="") as fh:
        sites = {row["site"]: (float(row["lat"]), float(row["lon"]))
                 for row in csv.DictReader(fh, skipinitialspace=True)}
    outdir = os.path.join(HERE, "figures")
    os.makedirs(outdir, exist_ok=True)
    colors = plt.colormaps["viridis"](np.linspace(0.1, 0.9, 5))
    for biome, names in BIOMES.items():
        data = {site: read_site(site) for site in names}
        fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True, sharey=True)
        for ax, site in zip(axes.flat, names):
            lat, lon = sites[site]
            ax.set_title(f"{site} ({lat:.2f}°, {lon:.2f}°)")
            records = data[site]
            if records is None:
                ax.text(0.5, 0.5, "No seed run output", ha="center", va="center",
                        transform=ax.transAxes)
                continue
            for color, year in zip(colors, range(2000, 2050, 10)):
                ages, density, _ = records[year - 2000][2]
                ax.plot(ages, density, color=color, marker=".", label=f"January {year}")
            ax.plot(np.arange(50), [r[0] for r in records], color="black", linewidth=3,
                    label="Site VEGC vs elapsed time")
            ax.grid(alpha=0.25)
            print(f"{site}: 50 January files; 5 age snapshots", flush=True)
        for ax in axes[-1, :]:
            ax.set_xlabel("Patch age class lower bound / elapsed model time (years)")
        for ax in axes[:, 0]:
            ax.set_ylabel("Vegetation carbon (kg C m$^{-2}$)")
        handles, labels = next(
            (ax.get_legend_handles_labels() for ax in axes.flat if ax.lines), ([], [])
        )
        fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=9)
        fig.suptitle(f"{biome.replace('_', ' ').title()} — seed PPE instance 0001\n"
                     "Age-bin patch density vs site-area mean over elapsed time")
        fig.tight_layout(rect=(0, 0.12, 1, 0.93))
        path = os.path.join(outdir, f"seed_vegc_patch_age_{biome}_0001.png")
        fig.savefig(path, dpi=150)
        plt.close(fig)
        print(f"Saved {path}", flush=True)
        plot_pfts(biome, names, data, sites, colors, outdir)


if __name__ == "__main__":
    main()
