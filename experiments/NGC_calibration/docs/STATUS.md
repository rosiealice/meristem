# NGC_calibration status (2026-12-05, 22:30)

## Experiment

Latin-hypercube FATES PPE (10 members) at six tower sites, CRUJRA forcing, land use on.
Each site runs as one multi-instance case (`<site>_ngc_lh_ninst`, `--ninst 10 --multi-driver`).

## Runs

| Site | Run state | Notes |
|---|---|---|
| Harvard | finished 100 yr (2000–2099) | archive and compress done |
| Kennedy | finished 100 yr (2000–2099) | archive and compress done |
| Niwot_Ridge | finished 100 yr (2000–2099) | archive and compress done |
| Changbaishan | finished 100 yr (2000–2099) | archive and compress done |
| Hurdal | finished 100 yr (2000–2099) | archive and compress done |
| Hyytiala | finished 100 yr (2000–2099) | resubmitted after an earlier stall |

### Baseline continuation (2100 → 2200), in progress

The original baseline cases were resubmitted for two more 50-year segments, continuing from the
2100-01-01 restarts in each run directory (`clm2_0001.r.2100-01-01-00000.nc`, present for all six sites).
Command used (from `scripts/`):

```bash
./ppe_ninst.sh resubmit 2
```

Status at 2026-12-05 22:30:
- Hyytiala and Hurdal failed at startup earlier because the case namelists pointed at a missing
  `experiments/NGC_calibration/output_LH/ngc_lh_NNNN.json`. The parameter files are in `params/ensemble/`.
  Fix: `./ppe_ninst.sh nl` regenerated every baseline `user_nl_clm_*` to use `params/ensemble`. Then
  `./ppe_ninst.sh resubmit 2` submitted all six baselines (about 13:10).
- Running: Hyytiala (job 1850372), Harvard (1850574), Kennedy (1850753), Niwot_Ridge (1850754),
  Changbaishan (1850755), Hurdal (1850756). Their `st_archive` and `compress` jobs are queued.
- The `ERROR` lines in the land logs are FATES output variable names (e.g. `FATES_CBALANCE_ERROR`), not failures.
- `CONTINUE_RUN=TRUE` and `RESUBMIT=2` are set in each baseline case.
- The high-CO2 variant jobs were not rechecked in this session (see that section).

`resubmit` skips a case that is still queued. Its restart pointers in the run directory override
`finidat`, so a clean restart needs the run directory's `rpointer.*` files to be from 2100.

Settings used for the 100-year runs were applied to each case directly: `STOP_OPTION=nyears`,
`STOP_N=50`, `RESUBMIT=1`, `CONTINUE_RUN=FALSE`, `JOB_WALLCLOCK_TIME=10:00:00`. These are not yet
in `config.sh` or `ppe_ninst.sh`.

Each 10-member job uses `preproc` (10 cores, about 6 to 8 GB per core requested) and bills per core.

## Known issues

- An earlier Hyytiala ninst run stalled at 2000-01-17 and was cancelled and resubmitted. The cause
  is not known.
- Baseline restarts failed at FATES parameter read (missing `output_LH/`). Fixed by regenerating namelists
  (`./ppe_ninst.sh nl`). Run `nl` after any change to `params/ensemble`.
- A single-site run writes about one model year per minute. The 10-member ninst job runs in
  roughly 1.2 to 1.5 times that per year, so segment times are about 5 to 8 hours, within the
  10-hour limit.
- Land use after 2024 (end of the LUH3 file) is assumed to hold the last year. Not verified.
- DATM years (1920–1940) and `SYR`/`EYR` in `config.sh` (1940–1960) disagree. Not yet resolved.

## Analysis

Scripts in `analysis/`:

- `plot_ppe_timeseries.py`: monthly or annual time series of FATES_VEGC, FATES_GPP and FATES_LAI for
  all members, read straight from the monthly files (no cache). `find_members(site, tape, years, suffix)`
  selects the baseline (`""`) or a variant (e.g. `co2x2_cont`).
- `plot_ppe_scatter.py`: end-of-run FATES_VEGC (mean of final 12 months) against each Latin-hypercube
  multiplier, all sites in one 3×6 figure. Emulator is a GP with bounded noise (0.01–1) and length scale (0.3–10);
  leave-one-out R² is in each column title.
- `plot_ppe_delta_vegc.py`: ΔVEGC = mean(last 12 months) − mean(first 12 months) per member. Reads only the
  first and last 12 monthly files. Options: `--suffix`, `--relative` ((end − beg)/beg), `--sites`, `--tape`.
  Writes `scatter_all_h0a_dVEGC*.png` (the script's default name) and `scatter_all_h0a_relDVEGC*.png`.
- `plot_ppe_delta_vegc_pft.py`: per-PFT ΔVEGC from `FATES_VEGC_APPF` (age classes summed via
  `fates_pftmap_levagepft`). One figure per PFT, sites as columns, PFTs 3 and 5 absent at all sites so not plotted.
  Sites with fewer than 3 members having a nonzero start value are skipped. Options: `--relative`, `--suffix`.
- `compare_xu_recovery.py`: compares baseline annual mean FATES_VEGC with the Xu et al. (Zenodo 18168285)
  Chapman-Richards recovery curves, nearest 1° cell, `AGB = agbmax (1−exp(−b t))^c + d` (Mg ha⁻¹), converted to
  kgC m⁻² with carbon fraction 0.5. Age is taken as year − 2100. The curves are tropical and the model
  stands are not bare ground, so this is a rough comparison. The Zarr is read from
  `https://s3.gfz.de/dog.atlaseo-glm.eo-gridded-data/collections/XU_RECOVERY_CURVES/XU_RECOVERY_CURVES_v1.0.zarr`
  (needs `zarr`, `xarray`, `aiohttp`, `requests`). Output: `figures/compare_xu_recovery*.png`.

Figures in `analysis/figures/`:

- `Hurdal_0010_VEGC_january_timeseries.png`, `Kennedy_ngc_lh_0009_VEGC_january_timeseries.png`
- `scatter_all_h0a_VEGC_end.png` (all sites, baseline)
- `scatter_all_h0a_deltaVEGC.png` and `scatter_all_h0a_relDVEGC.png` (all sites, high-CO2 variant)
- Older per-site time series and scatter figures from the earlier run are still present.
- `scatter_all_h0a_dVEGC_co2x2_cont.png` and `scatter_all_h0a_relDVEGC_co2x2_cont.png` are duplicates from the script and can be deleted.

Plots use only what is in the archive. Sites with 50 years use what exists.

LOO R² for ΔVEGC (relative): Hyytiala 0.12, Harvard 0.60, Kennedy 0.56, Niwot_Ridge 0.76,
Changbaishan 0.83, Hurdal 0.91. Hyytiala's emulator is poorly determined; the user flagged it as overfit.
The relative ΔVEGC is unstable when the start value is near zero.

Timing: 10 cores on one node made Changbaishan's 12,000 monthly files take about 3 minutes of wall time.

## Second ensemble (restart, 2x CO2)

Intended to restart from the 2100-01-01 end state of each baseline member and double CO2 (734 ppm), for 100 more years.
Cases are `<site>_ngc_lh_ninst_co2x2_cont`.

Create command (run from `scripts/`; log at `/cluster/work/users/rosief/create_co2x2_cont.log`):

```bash
VARIANT=co2x2_cont ./ppe_ninst.sh create
```

Status:
- All six cases were built and submitted. The variant `write_nl()` sets per-instance `finidat`.
- Hurdal's variant restarts began at 2050, not 2100. Its first segment ran from 2000 and resumed from its own
  restart pointers, which override `finidat`. Its January VEGC series covers 2000–2099 (baseline) and 2050–2098 (variant).
- Kennedy's variant starts at about 13.6 kg C m⁻² (instance 0010), matching the baseline's 2099 value, so it is a continuation.
- Hyytiala and Changbaishan variants were running at the last check. Hurdal and Kennedy were compressing.
  Harvard and Niwot_Ridge were not in the queue; their status is unverified.
- Do not cancel these jobs without asking. Their run directories and archives need clearing before a clean restart from 2100.

## Commit state

Code and docs are committed on branch `NGC_calibration`. Figures under `analysis/figures/` are not committed
(several are tracked and modified). The per-PFT and Xu comparison figures are regenerated outputs.

## Next steps

1. Check the baseline jobs (`squeue -u rosief`) and confirm each reaches the 2150 and 2200 segments without errors.
2. Check the high-CO2 variant jobs for all six sites, including Harvard and Niwot_Ridge. Confirm they restart from 2100 (not 2050).
3. Once the variants finish, rerun `plot_ppe_delta_vegc.py --suffix co2x2_cont` and `--relative`, and view the output before reporting.
4. Review the `compare_xu_recovery.py` output (run 22:20, shell 414) and decide whether the comparison is meaningful for these temperate sites.
5. Move the 100-year settings into `config.sh` or `ppe_ninst.sh`.
6. Delete the unused 60 `_000N` member clones and their run directories, after asking.
7. Delete the duplicate `*_co2x2_cont.png` figures.
