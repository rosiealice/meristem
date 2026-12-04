# NGC_calibration status (2026-12-04, 13:43)

## Experiment

Latin-hypercube FATES PPE (10 members) at six tower sites, CRUJRA forcing, land use on.
Each site runs as one multi-instance case (`<site>_ngc_lh_ninst`, `--ninst 10 --multi-driver`).

## Runs

| Site | Run state | Notes |
|---|---|---|
| Harvard | finished 100 yr | archive and compress done |
| Kennedy | finished 100 yr | compress running (job 1846551) |
| Niwot_Ridge | finished 100 yr | archive and compress done |
| Changbaishan | finished 100 yr | archive and compress done |
| Hurdal | run finished; compress running (job 1847134) | |
| Hyytiala | running (job 1847135), about 5 h 45 min elapsed at 13:43 | resubmitted after an earlier stall; archive (1847136) and compress (1847137) pending |

Settings used for the 100-year runs were applied to each case directly: `STOP_OPTION=nyears`,
`STOP_N=50`, `RESUBMIT=1`, `CONTINUE_RUN=FALSE`, `JOB_WALLCLOCK_TIME=10:00:00`. These are not yet
in `config.sh` or `ppe_ninst.sh`.

Each 10-member job uses `preproc` (10 cores, about 6 to 8 GB per core requested) and bills per core.

## Known issues

- An earlier Hyytiala ninst run stalled at 2000-01-17 and was cancelled and resubmitted. The cause
  is not known.
- A single-site run writes about one model year per minute. The 10-member ninst job runs in
  roughly 1.2 to 1.5 times that per year, so segment times are about 5 to 8 hours, within the
  10-hour limit.
- Land use after 2024 (end of the LUH3 file) is assumed to hold the last year. Not verified.
- DATM years (1920–1940) and `SYR`/`EYR` in `config.sh` (1940–1960) disagree. Not yet resolved.

## Analysis

Scripts in `analysis/`:

- `plot_ppe_timeseries.py`: monthly or annual time series of FATES_VEGC, FATES_GPP and FATES_LAI for
  all members, read straight from the monthly files (no cache). Reads in parallel, one worker per member.
- `plot_ppe_scatter.py`: end-of-run FATES_VEGC (mean of final 12 months) against each
  Latin-hypercube multiplier, one figure per site with three panels.

Figures in `analysis/figures/`:

- Time series: `ppe_<site>_h0a[_annual].png`. Hyytiala and Changbaishan (annual) exist.
- Scatter: `scatter_<site>_h0a_VEGC_end.png`. Niwot_Ridge, Harvard, Kennedy and Changbaishan exist.

Timing: 10 cores on one node made Changbaishan's 12,000 monthly files take about 3 minutes of wall time.
A full six-site plot pass is not finished yet.

## Uncommitted changes

- `config.sh` (`set_lu_nl` takes an optional file argument)
- `ppe_ninst.sh` (new)
- Reorganised folders (`scripts/`, `analysis/`, `params/`, `preprocess/`, `docs/`); the commit that does this is the one that moved these files.
- This file, and the README update

## Next steps

1. Wait for Hurdal and Hyytiala to finish, then plot them.
2. Move the 100-year settings into `config.sh` or `ppe_ninst.sh`.
3. Commit and push after review.
4. Delete the unused 60 `_000N` member clones and their run directories.
