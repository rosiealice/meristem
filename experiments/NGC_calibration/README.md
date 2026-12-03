# NGC_calibration: FATES single-point PPE on Betzy

A parameter perturbation ensemble (PPE) of NorESM/CTSM-FATES single-point runs:
6 tower sites × 10 Latin-hypercube parameter files = 60 cases. Each case is a
`--keepexe` clone of one built baseline case per site, so the ensemble needs no rebuilding.

## Files

| File | Purpose |
|---|---|
| `sites.csv` | Sites to run (`site,lat,lon`). Read by every script. |
| `config.sh` | Shared settings: forcing years, paths, project, compset, run length, PPE locations. Edit this, not the scripts. |
| `make_datm.sh` | Subsets CRUJRA forcing, domain and surface data for each site into `$DATADIR/<site>`. |
| `subset_crujra_sites.py` | Point extractor used by `make_datm.sh`. |
| `make_lu.sh` | Extracts the nearest gridcell of the global FATES land-use files (`fluh_timeseries`, `flandusepftdat`) for each site into `$DATADIR/<site>`. |
| `make_base_cases.sh` | Creates and builds one baseline case per site (`$BASEDIR/<site>_sgp_fates`). |
| `ppe.sh` | Creates, submits, resubmits and reports on the PPE cases. |
| `param_dir/main.csv`, `lh_config.yaml` | meristem parameter design: Latin hypercube over `fates_mort_ip_size_senescence` ±25%, `fates_mort_bmort` ±50% and `fates_mort_r_size_senescence` ±25%. |
| `default_fates_param.json` | Default parameters (copy of `fates_params_noresm.json`). |
| `output_LH/` | Generated parameter files `ngc_lh_0000.json` … `ngc_lh_0009.json`, plus a key. |
| `analysis/plot_fates_timeseries.py` | Plots FATES_LAI, FATES_GPP and FATES_VEGC time series. |

## Workflow

```bash
cd /cluster/work/users/rosief/git/meristem/experiments/NGC_calibration
```

### 1. Forcing and surface data (only when it needs regenerating)

```bash
./make_datm.sh [sites.csv]
```

- Run it with the system Python 3.10, not the meristem 3.12 venv.
- Don't run it while jobs are using the data: overwriting files that running jobs have open
  is the suspected cause of earlier 0-byte surface files.

### 1b. FATES land-use data (about 1.5 minutes per site)

```bash
./make_lu.sh [sites.csv]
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
./make_base_cases.sh [sites.csv]            # create, set up and build
SUBMIT=1 ./make_base_cases.sh [sites.csv]   # ...and submit the baselines too
```

Every baseline must be built (`BUILD_COMPLETE=TRUE`) before you create the PPE.

Running `make_base_cases.sh` again deletes and rebuilds the baselines, which replaces the
build directory that the PPE clones share. To make another set of baselines with different
namelist settings (e.g. land use on), clone the built ones instead (no build):

```bash
CASE_SUFFIX=sgp_fates_lu CLONE_FROM=sgp_fates ./make_base_cases.sh   # SUBMIT=1 to also submit
```

### 3. PPE

```bash
./ppe.sh create          # clone each site's baseline for each parameter file
./ppe.sh submit          # submit cases that haven't been submitted yet
./ppe.sh status          # one line per case: queued or idle, plus its last status entry
./ppe.sh resubmit [N]    # continue idle cases from their last restart, with RESUBMIT=N
./ppe.sh nl              # rewrite fates_paramfile and land-use settings in existing cases
```

- Cases are named `<site>_ngc_lh_000N` and go in `$PPEDIR` (`cime/scripts/ppe_NGC`).
- Each case has `fates_paramfile = '.../output_LH/ngc_lh_000N.json'` in `user_nl_clm`.
- `create` skips cases that already exist.
- `submit` skips cases that were already submitted.
- `resubmit` skips cases that are still in the queue. It sets `CONTINUE_RUN=TRUE` if the
  case has restart files, otherwise it starts the case from the beginning.

Limit any command with environment variables:

```bash
SITES="Hyytiala Hurdal" MEMBERS="0000 0001" ./ppe.sh submit
FORCE=1 ./ppe.sh create    # recreate existing cases
FORCE=1 ./ppe.sh submit    # submit again even if already submitted
USE_LU=0 ./ppe.sh nl       # remove the land-use settings from existing cases
```

## Regenerating the parameter files

```bash
module load Python/3.12.3-GCCcore-13.3.0
source /cluster/work/users/rosief/git/meristem/.venv/bin/activate
meristem paramgen lh_config.yaml
```

## Plotting

```bash
python analysis/plot_fates_timeseries.py --dirs <archive/case/lnd/hist> [...] --tape h0a --out fig.png
```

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
