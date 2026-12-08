# Plan: regrowth comparison at 12 new sites

Goal: repeat the Xu / GAMI–CCI regrowth comparison (`analysis/compare_xu_recovery.py`) for
12 new sites: 4 subtropical/tropical Chinese forests, 4 Scandinavian forests, 4 SE US forests.
Each site gets the same 10-member Latin-hypercube PPE used for the original six sites
(`params/ensemble/ngc_lh_0000.json` … `ngc_lh_0009.json`), run as one `ppe_ninst.sh` case.

## Sites (`sites_regrowth.csv`)

| Group | Site | Lat | Lon | Notes |
|---|---|---|---|---|
| China | Xishuangbanna | 21.93 | 101.27 | tropical seasonal rainforest (Mengla) |
| China | Bawangling | 19.07 | 109.10 | Hainan tropical rainforest |
| China | Dinghushan | 23.17 | 112.54 | subtropical monsoon evergreen broadleaf |
| China | Ailaoshan | 24.53 | 101.02 | subtropical evergreen; strictly not tropical |
| Scandinavia | Norunda | 60.09 | 17.48 | Sweden, hemiboreal |
| Scandinavia | Degero | 64.18 | 19.56 | Sweden, boreal |
| Scandinavia | Sodankyla | 67.36 | 26.64 | Finland, boreal |
| Scandinavia | Hyltemossa | 56.10 | 13.42 | Sweden, southern |
| SE US | Duke | 35.97 | -79.09 | Duke Forest, NC |
| SE US | Ordway | 29.74 | -82.16 | Ordway-Swisher, FL |
| SE US | Talladega | 32.95 | -87.39 | AL |
| SE US | JonesCenter | 31.19 | -84.47 | Jones Ecological Research Center, GA |

Coordinates are approximate and were not checked against tower metadata. Confirm before
interpreting site-level results.

## Settings

- `CSV=$PWD/sites_regrowth.csv` for every script. The original six sites in `sites.csv` are not touched.
- Forcing and surface data: `scripts/make_datm.sh sites_regrowth.csv` (CRUJRA 0.5°, 1940–1960 datm years as in `config.sh`).
- Land use: `scripts/make_lu.sh sites_regrowth.csv` (about 1.5 min per site).
- Baselines: `scripts/make_base_cases.sh sites_regrowth.csv` (build only, no submit).
- PPE: `CSV=... scripts/ppe_ninst.sh create`, then `submit`.
  - `NINST_STOP_N=50`, `NINST_WALLCLOCK=10:00:00`, `NINST_RESUBMIT=4`, so five 50-year segments give 2000–2249 (matches the original six sites).
- Analysis: run `fit_global_regrowth.py` and `compare_xu_recovery.py` with the new CSV and a new model cache directory. The old six-site outputs are not overwritten.

## Steps and status

1. [x] Write `sites_regrowth.csv`.
2. [x] Forcing and surface data (`make_datm.sh`): 12/12 sites, 64 datm files and one surface file each; log `/tmp/new_datm.log`.
3. [ ] Land-use files (`make_lu.sh`).
4. [ ] Baseline builds (`make_base_cases.sh`), one per site.
5. [ ] `ppe_ninst.sh create` and `submit` for each site.
6. [ ] Monitor queue and restarts (`ppe_ninst.sh status`); confirm 2000–2249 output in each archive.
7. [ ] GAMI–CCI pixel extraction for the 12 site windows (±2°, `fit_global_regrowth.py`).
8. [ ] Model VEGC cache for the new sites (`compare_xu_recovery.py --sites` option, if needed).
9. [ ] Plot the 12-site comparison and check the figure.
10. [ ] Commit scripts and this plan (not figures or run outputs).

## Risks

- Ninst runs have been slow (about 5–8 h per 50 years for Hyytiala). Five segments per site
  may take a day or more, and earlier runs stalled once.
- Preproc allows 12 running jobs per user. Twelve sites queued at once will queue behind each other.
- The GAMI age is compared with model years since 2000 (unverified mapping, shape check only).
- Ailaoshan and Dinghushan are subtropical, not tropical.
