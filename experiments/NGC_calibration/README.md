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

### 2. Baseline cases (one per site)

```bash
./make_base_cases.sh [sites.csv]            # create, set up and build
SUBMIT=1 ./make_base_cases.sh [sites.csv]   # ...and submit the baselines too
```

Every baseline must be built (`BUILD_COMPLETE=TRUE`) before you create the PPE.

### 3. PPE

```bash
./ppe.sh create          # clone each site's baseline for each parameter file
./ppe.sh submit          # submit cases that haven't been submitted yet
./ppe.sh status          # one line per case: queued or idle, plus its last status entry
./ppe.sh resubmit [N]    # continue idle cases from their last restart, with RESUBMIT=N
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
- `submit`, `resubmit`, `make_base_cases.sh` and `make_datm.sh` have not been tested end-to-end yet.
