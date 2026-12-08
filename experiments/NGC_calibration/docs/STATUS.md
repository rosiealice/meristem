# NGC_calibration status (2026-12-05, 22:30)

## Mortality APPF snapshots (2026-12-07)

New `<site>_ngc_lh_ninst_appf` hybrid cases ran for one month from the
latest complete ten-member baseline restart, with `FATES_VEGC_APPF` and
`FATES_PATCHAREA_APPF` on the monthly history tape. These are new hybrid
initializations, not bit-for-bit continuations of the original cases.
All 160 outputs were checked for both fields and for consistency between
summed APPF biomass and site VEGC.

- Hyytiala and the ten available newer sites: January 2100.
- Hurdal, Niwot Ridge, Harvard, Kennedy and Changbaishan: January 2250.
- Xishuangbanna and CA-Obs were skipped: neither has a baseline mortality
  case or restart.
- The new cases share the separately compiled and tested executable in
  `/cluster/work/users/rosief/noresm/Norunda_ngc_lh_ninst_appf/bld`; original
  cases and their executables were not changed.

Generate member 0001 PFT-age and GAMI–CCI comparisons for both site groups:

```bash
python analysis/plot_seed_pft_age_gami.py --ensemble mortality \
  --gami-binned-dir /cluster/work/users/rosief/regrowth_fit_seed \
  --gami-fits /cluster/work/users/rosief/regrowth_fit_seed/regrowth_fits.csv \
  --original-gami-binned-dir /cluster/work/users/rosief/regrowth_fit \
  --original-gami-fits /cluster/work/users/rosief/regrowth_fit/regrowth_fits.csv
```

PFT curves use VEGC divided by PFT-present patch area, joined across empty
bins. Their above-ground values are approximate: the woody above-ground fraction
is applied to all vegetation carbon. The direct site above-ground time series
uses the original baseline through the year before the restart and the new
hybrid snapshot at the endpoint; simulation year 2000 is aligned to age zero.

For an independent check of the binning, run:

```bash
python analysis/plot_mortality_restart_pft.py
```

The resulting `mortality_*_restart_patch_vs_appf_*.png` figures compare
individual restart patches at their actual ages with the preceding monthly
APPF ratios at bin lower bounds. Restart points are not joined; history points
are joined across gaps. Larger restart markers indicate larger patches.
The restart is instantaneous, whereas APPF is a monthly average, and
PFT-present area counts an entire patch even when the PFT is scarce. The
above-ground variant multiplies total vegetation C by the woody fraction and
is therefore approximate; it also overlays GAMI–CCI observations and fits per
land area, which are not PFT-specific. Individual patch values are also in
`analysis/figures/mortality_restart_patch_pft_values.csv`.

For original-site top-canopy cover by individual restart patch, run
`python analysis/plot_mortality_restart_canopy.py`. It sums cohort crown area
in canopy layer 1 by PFT and divides by the whole patch area; zero-cohort
patches are included. PFTs present only in lower layers contribute zero.
This is FATES top-layer crown footprint, not satellite tree-cover fraction;
the APPF canopy history diagnostic sums across layers and is not overlaid.

Run `python analysis/plot_ensemble_restart_regrowth.py` to compare unbinned
restart patch points for all ten seed and mortality members. Each ensemble
uses its latest restart date common to all ten members, so dates can differ.
Above-ground PFT carbon is reconstructed as leaf carbon plus the PFT's woody
above-ground fraction times sapwood, structural and storage carbon, following
the site above-ground history diagnostic. Points use fixed sizes and represent
PFT carbon per entire patch area. The source values and member IDs are saved
in `analysis/figures/ensemble_restart_aboveground_patch_values.csv`.

Run `python analysis/plot_mortality_restart_ip_size.py` for mortality-only
restart plots coloured by member's shared `fates_mort_ip_size_senescence`
multiplier relative to PFT defaults. The discrete colour scale is ordered by
multiplier, not spaced proportionally; marker shapes indicate PFT. For PFTs
without an ip_size parameter, colour still identifies the ensemble member.

Run `python analysis/plot_mortality_restart_cohort_height.py` to plot restart
cohort heights against patch age for mortality member 0001, PFTs 1–6. Each
fixed-size point is one cohort, not weighted by abundance or patch area; colours
indicate PFT. Dates are the latest common to all ten members and can differ by
site. The underlying data are in
`analysis/figures/mortality_restart_cohort_height_0001.csv`.
Add `--p95` to create separate figures with a per-patch tree-count-weighted
95th percentile over PFTs 1–6. This is the lowest cohort height whose cumulative
tree count reaches 95% of the patch's tree count, without interpolation.
Patches without a positive tree count have no percentile. The percentile values
and tree counts are saved in
`analysis/figures/mortality_restart_patch_height_p95_0001.csv`.
Use `--crown-p95` to compare the tree-count P95 with crown-only and whole-patch
area-weighted P95 heights. Both use top-layer tree cohorts (PFTs 1–6), to
avoid counting overlapping lower-layer crowns. `fates_cohort_area` is the area
of the entire cohort and already incorporates plant abundance. The whole-patch
metric assigns zero height to the patch area without a top-layer tree crown,
including bare ground and any non-tree cover; the crown-only percentile excludes
this area. A patch with no top-layer tree crowns has no crown-only percentile.
Values are in `analysis/figures/mortality_restart_patch_height_crown_p95_0001.csv`.
Use `--p95-comparison` for separate plots showing only the tree-count and
whole-patch P95 values, without individual cohorts or the crown-only P95.
Run `python analysis/plot_niwot_cohort_height_histograms.py` for Niwot Ridge
member 0001 cohort-height histograms by the parameter file's patch-age
classes. Each cohort counts once, irrespective of plant abundance or patch
area; classes without tree cohorts are labelled.
Use `python analysis/plot_niwot_patch_height_histograms.py` for separate
histograms of individual patches, ordered by actual patch age. The vertical
axis is tree density per hectare per 2 m height bin, using cohort plant counts
divided by patch area. It uses a shared logarithmic scale; zero-density bins
are omitted.
Run `python analysis/plot_niwot_cohort_crowns.py` for individual-patch
cohort rectangles: each uses restart cohort crown area as its width and spans
75–100% of cohort height vertically. All start at x=0, so overlap is schematic,
not the model's spatial arrangement; all canopy layers are included. Horizontal
scales vary by patch.
Add `--stacked` to place rectangles consecutively within each canopy layer,
ordered tallest first; each layer restarts at zero and the placement is
schematic. The accompanying CSV records each layer and rectangle's left edge.
Add `--layer-mean` alongside `--stacked` to show the top-layer tree-cohort
height weighted by cohort crown area. This is a mean over tree-covered
top-layer area and excludes any area without a tree crown. It is undefined
for patches without a positive top-layer tree crown area.
Add `--land-use` to `--stacked --layer-mean` to show primary and secondary
patches in separate rows, with patch area inside each panel. Patches with other
land-use labels are omitted; the labels come from `fates_patchdistturbcat`.
Use `--site Hurdal` to plot Hurdal instead of Niwot Ridge. Use `--restart PATH`
to plot a specific member 0001 restart for the selected site; output
filenames include its case and date. Patch indices are snapshot-local and do
not establish patch identity across restarts. Panels show tree cohorts only,
so a panel with no trees may still contain non-tree cohorts.
Add `--area-proportional` with `--stacked --layer-mean --land-use` to join
patches by land-use category using one common area scale for both rows. Patch
positions and areas are also saved in a CSV; horizontal crown placements are
still schematic, and small patches can be difficult to see.
Add `--pft-background` to shade each patch by its restart no-competition PFT
label and label patch age above it. Tree bars use their actual cohort PFT,
which can differ from the patch label. The patch table includes land-use and
no-competition PFT labels and geometry.
Add `--all-cohorts` to the PFT-shaded plot to include non-tree cohorts. The
blue mean line remains a tree-only top-layer mean, including in mixed patches.
Add `--slide` for a 16:9 figure with larger text, vertical land-use labels and
leader lines connecting age labels to narrow patches.
Add `--other-land-use` to the slide plot for rangeland, pasture and cropland
rows, using the largest land-use category as the common area scale. The
no-competition bare-ground label is not a land-use category and is excluded.
Use `--all-land-use` instead of `--other-land-use` to show all five categories
on one figure without age labels. Patch and cohort widths are fractions of
the total restart patch area (including bare ground); the shared x-axis ends at
the largest category total rather than one.
Add `--top-layer-only` to plot only canopy-layer-1 cohorts, with pasture and
cropland sharing a 0–2 m height scale. The script rejects a layer-1 cohort
taller than 2 m in those categories rather than silently clipping it.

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

Create command (run from `scripts/`; log at `/cluster/work/users/rosief/ngc_calibration_logs/create_co2x2_cont.log`):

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

## Seeding PPE (10 members, 10 sites)

Latin-hypercube PPE over seeding and allometry parameters, for the ten ninst sites (Duke, Bawangling,
Dinghushan, Ailaoshan, Norunda, Sodankyla, Hyltemossa, Ordway, Talladega, JonesCenter).

- Parameters: `fates_recruit_init_density`, `fates_recruit_seed_germination_rate` (per PFT),
  `fates_allom_d2ca_coefficient_max` and `_min` (per PFT). Each bound is 0.5× to 2× the default in
  `params/default_fates_param.json`.
- `d2ca_max` and `d2ca_min` share one LH dimension (`group_name=d2ca` in `params/seed_param_dir/main.csv`),
  so they are always equal. Verified in all 10 members. The LH key has 3 dimensions.
- Member files: `params/ensemble_seed/ngc_seed_0000–0009.json`, key `ngc_seed_key.csv`, config `params/ngc_seed_config.yaml` (seed 20260101).
- Cases: `<site>_ngc_seed_ninst` in `cime/scripts/ppe_NGC/`. Parameter files were set with
  `CSV=sites_regrowth.csv PARAMDIR=$PWD/params/ensemble_seed PARAM_PREFIX=ngc_seed ./scripts/ppe_ninst.sh nl`.
- The clones were missing the hidden `.case.run` batch scripts, so `./case.setup` was run in each clone first.
  Without it, `case.submit` fails with "Do not know about batch job case.run".
- Submitted 2026-12-05 (submit log `/cluster/work/users/rosief/ngc_calibration_logs/submit_seed_all.log`). Job IDs for `case.run`:

| Site | case.run job |
|---|---|
| Duke | 1856681 |
| Bawangling | 1856684 |
| Dinghushan | 1856687 |
| Ailaoshan | 1856690 |
| Norunda | 1856693 |
| Sodankyla | 1856696 |
| Hyltemossa | 1856699 |
| Ordway | 1856702 |
| Talladega | 1856705 |
| JonesCenter | 1856708 |

Each case's `st_archive` and `compress` are chained with `afterok` dependencies. Run status not yet checked.

## Crash history (ninst LH runs)

The ninst runs crashed repeatedly. Causes found and fixed:
- Clone datm streams still pointed at Duke forcing files. Fixed in `user_nl_datm_streams_*`, `Buildconf/datmconf`, and the run directories.
- Clones kept Duke's `PTS_LON`/`PTS_LAT` because `create_clone` does not run `user_mods/shell_commands`. Fixed per site. Surface-domain mismatch errors come from this (`surfrdMod.F90:122`).
- Current status of the ninst jobs is not confirmed in this update.

## APPF history outputs (FATES)

- `FATES_PATCHAREA_APPF`, `FATES_LAI_APPF` and `FATES_CANOPYAREA_APPF` were added to
  `FatesHistoryInterfaceMod.F90` and committed locally as `53773560` on branch `extra_appf-history-outputs`.
- They are registered only in NOCOMP fixed-biogeography mode, so they do not appear in the PPE output yet.
- Push to `rosiefisher` failed with a VS Code credential-socket error. Not pushed.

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
