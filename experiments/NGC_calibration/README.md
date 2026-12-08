# NGC_calibration: FATES single-point PPE on Betzy

A parameter perturbation ensemble (PPE) of NorESM/CTSM-FATES single-point runs:
6 tower sites × 10 Latin-hypercube parameter files = 60 cases. Each case is a
`--keepexe` clone of one built baseline case per site, so the ensemble needs no rebuilding.

## Files

| Path | Purpose |
|---|---|
| `config.sh` | Shared settings: forcing years, paths, project, compset, run length, PPE locations. Edit this, not the scripts. |
| `sites.csv` | Sites to run (`site,lat,lon`). Read by every script. |
| `scripts/make_datm.sh` | Subsets CRUJRA forcing, domain and surface data for each site into `$DATADIR/<site>`. |
| `preprocess/subset_crujra_sites.py` | Point extractor used by `make_datm.sh`. |
| `scripts/make_lu.sh` | Extracts the nearest gridcell of the global FATES land-use files (`fluh_timeseries`, `flandusepftdat`) for each site into `$DATADIR/<site>`. |
| `scripts/make_base_cases.sh` | Creates and builds one baseline case per site (`$BASEDIR/<site>_sgp_fates`). |
| `scripts/ppe.sh` | Creates, submits, resubmits and reports on the PPE cases (one case per member). |
| `scripts/ppe_ninst.sh` | Multi-instance PPE: one case per site with all 10 members as instances in one job. |
| `params/param_dir/main.csv`, `params/lh_config.yaml` | Parameter design: Latin hypercube over `fates_mort_ip_size_senescence` ±25%, `fates_mort_bmort` ±50% and `fates_mort_r_size_senescence` ±25%. |
| `params/default_fates_param.json` | Default parameters (copy of `fates_params_noresm.json`). |
| `params/ensemble/` | Generated parameter files `ngc_lh_0000.json` … `ngc_lh_0009.json`, plus a key. Not versioned. |
| `analysis/plot_ppe_timeseries.py` | Time series of FATES_VEGC, GPP and LAI for all members at each site. |
| `analysis/plot_ppe_scatter.py` | End-of-run FATES_VEGC against each parameter multiplier, one figure per site. |
| `analysis/plot_fates_timeseries.py` | Earlier single-run time series plot. |
| `analysis/plot_restart_canopy_gif.py` | Looping GIF of the layer-1 canopy (cohort boxes) through a run directory's restarts. |
| `analysis/plot_restart_canopy_trees.py` | Illustrated version with trees, grass and a last-restart PNG; see `analysis/README_restart_canopy_trees.md`. |
| `analysis/figures/` | Output PNGs. |
| `docs/STATUS.md` | Current state of the runs, known issues and next steps. |
| `docs/notes.md` | Notes on the CRUJRA subsetting run. |

## Workflow

```bash
cd /cluster/work/users/rosief/git/meristem/experiments/NGC_calibration
```

### 1. Forcing and surface data (only when it needs regenerating)

```bash
scripts/make_datm.sh [sites.csv]
```

- Run it with the system Python 3.10, not the meristem 3.12 venv.
- Don't run it while jobs are using the data: overwriting files that running jobs have open
  is the suspected cause of earlier 0-byte surface files.

### 1b. FATES land-use data (about 1.5 minutes per site)

```bash
scripts/make_lu.sh [sites.csv]
```

- CTSM reads `fluh_timeseries` and `flandusepftdat` on the model grid, so single-point runs
  need per-site files, not the global f09 ones. The source files are `LUH_SRC` and
  `LUPFT_SRC` in `config.sh` (TRENDY2026 LUH3 files).
- Output: `$DATADIR/<site>/fates_luh_<site>.nc` and `fates_lupft_<site>.nc`.
- The namelist settings are `LU_NL` in `config.sh`: `use_fates_lupft`, `use_fates_luh`,
  `use_fates_nocomp` and `use_fates_fixed_biogeog` all `.true.`, and
  `fates_harvest_mode = 'luhdata_area'`. These must be set explicitly; `build-namelist` does
  not turn them on from `use_fates_lupft` in this setup.
- `make_base_cases.sh` and `ppe.sh create` add these settings and the per-site file paths to
  `user_nl_clm`. Set `USE_LU=0` to leave land use off.

### 2. Baseline cases (one per site)

```bash
scripts/make_base_cases.sh [sites.csv]            # create, set up and build
SUBMIT=1 scripts/make_base_cases.sh [sites.csv]   # ...and submit the baselines too
```

Every baseline must be built (`BUILD_COMPLETE=TRUE`) before you create the PPE.

Running `make_base_cases.sh` again deletes and rebuilds the baselines, which replaces the
build directory that the PPE clones share. To make another set of baselines with different
namelist settings (e.g. land use on), clone the built ones instead (no build):

```bash
CASE_SUFFIX=sgp_fates_lu CLONE_FROM=sgp_fates scripts/make_base_cases.sh   # SUBMIT=1 to also submit
```

### 3. PPE

```bash
scripts/ppe.sh create          # clone each site's baseline for each parameter file
scripts/ppe.sh submit          # submit cases that haven't been submitted yet
scripts/ppe.sh status          # one line per case: queued or idle, plus its last status entry
scripts/ppe.sh resubmit [N]    # continue idle cases from their last restart, with RESUBMIT=N
scripts/ppe.sh nl              # rewrite fates_paramfile and land-use settings in existing cases
```

- Cases are named `<site>_ngc_lh_000N` and go in `$PPEDIR` (`cime/scripts/ppe_NGC`).
- Each case has `fates_paramfile = '.../params/ensemble/ngc_lh_000N.json'` in `user_nl_clm`.
- `create` skips cases that already exist.
- `submit` skips cases that were already submitted.
- `resubmit` skips cases that are still in the queue. It sets `CONTINUE_RUN=TRUE` if the
  case has restart files, otherwise it starts the case from the beginning.

Limit any command with environment variables:

```bash
SITES="Hyytiala Hurdal" MEMBERS="0000 0001" scripts/ppe.sh submit
FORCE=1 scripts/ppe.sh create    # recreate existing cases
FORCE=1 scripts/ppe.sh submit    # submit again even if already submitted
USE_LU=0 scripts/ppe.sh nl       # remove the land-use settings from existing cases
```

### 4. Multi-instance PPE (`ppe_ninst.sh`), one job per site

```bash
scripts/ppe_ninst.sh create          # create, set up and build <site>_ngc_lh_ninst (one per site)
scripts/ppe_ninst.sh submit          # submit cases not yet submitted
scripts/ppe_ninst.sh status          # queue state and last CaseStatus entry per case
scripts/ppe_ninst.sh resubmit [N]    # continue idle cases from their last restart, RESUBMIT=N
scripts/ppe_ninst.sh nl              # rewrite per-instance fates_paramfile/land-use settings
```

- Each case has `--ninst 10 --multi-driver`. Instance `NNNN` uses `user_nl_clm_NNNN`, which points
  at the NNNN-th parameter file (sorted). `member_map.txt` in the case directory gives the mapping.
- `NINST_MEM_PER_TASK` (default 8 GB) sets the `preproc` memory request per core.
  It is applied at setup, so set it before `create`.
- Output is in `$RUNROOT/<case>/run` and then `$ARCHIVE/<case>/lnd/hist`, named
  `<case>.clm2_NNNN.h0a.YYYY-MM.nc`.
- **100-year runs**: `create` sets `STOP_OPTION=nyears STOP_N=50 RESUBMIT=1 CONTINUE_RUN=FALSE
  JOB_WALLCLOCK_TIME=10:00:00`. Override with `NINST_STOP_N`, `NINST_RESUBMIT`, `NINST_WALLCLOCK`.
  Cases already created before this change need the same `xmlchange` calls by hand.
- Throughput: a single-site run wrote about one model year per minute. Ninst runs were much
  slower (Hyytiala is about 5 to 8 hours per 50 years); the cause is not yet known.
- Only one job per site should be queued. Check with `squeue -u $USER` before resubmitting.

## Plotting the ninst output

Run the plots on a compute node, not the login node (the login node is shared and slow):

```bash
module load NCO/5.1.9-iomkl-2022a
srun -A nn2345k -c 10 -n1 --mem=16G -t 01:00:00 \
  python3 -u analysis/plot_ppe_timeseries.py --annual          # all sites in sites.csv
srun -A nn2345k -c 10 -n1 --mem=16G -t 01:00:00 \
  python3 -u analysis/plot_ppe_scatter.py                      # sites with all 1200 months
```

- Both scripts read the archive and run directories directly. Options: `--sites`, `--years START END`,
  `--tape`, `--annual` (time series only), `--outdir`.
- Members are read in parallel (one worker per member, up to 10).
- Figures are written to `analysis/figures/`.
- The scatter script uses the mean of the final 12 monthly values for end-of-run FATES_VEGC.
- The 100-year settings are now applied by the script. Current status is in [docs/STATUS.md](docs/STATUS.md).

## Regenerating the parameter files

```bash
module load Python/3.12.3-GCCcore-13.3.0
source /cluster/work/users/rosief/git/meristem/.venv/bin/activate
meristem paramgen lh_config.yaml
```

## Plotting

For the single-case (`ppe.sh`) output, use `analysis/plot_ppe_timeseries.py` as above. It reads both
the ninst and per-member layouts.

## Notes and caveats

- Clones share the baseline's build directory, so rebuilding a baseline changes the
  executable for all of that site's members.
- `./ppe.sh submit` with no limits queues all 60 jobs at once.
- Compset: `2000_DATM%CRUJRA2024b_CLM60%FATES_SICE_SOCN_SROF_SGLC_SWAV`, resolution `CLM_USRDAT`.
  `DATM%1PT` does not work with the CRUJRA stream names.
- Model initialisation takes about 4–5 minutes before time stepping starts.
- Land use is applied by model year. With `RUN_STARTDATE=2000-01-01`, the runs use LUH
  year 2000 onwards; after 2024 it should stay at the last year in the file (not checked). The DATM climate years are set separately.
- `submit`, `resubmit`, `make_base_cases.sh` and `make_datm.sh` have not been tested end-to-end yet.
