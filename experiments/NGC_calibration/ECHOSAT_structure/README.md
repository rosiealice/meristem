# ECHOSAT and FATES height distributions

This comparison uses the 2020 ECHOSAT exports from
`/cluster/work/users/rosief/git/ECHOSAT_structure/exports/echosat_all_sites_2020.csv`
and FATES restarts from the archive or run directories. Run with Python 3 and
`numpy`, `netCDF4` and `matplotlib`:

```bash
python experiments/NGC_calibration/ECHOSAT_structure/compare_canopy_heights.py \
  --suffix ngc_lh_ninst
python experiments/NGC_calibration/ECHOSAT_structure/compare_canopy_heights.py \
  --suffix ngc_lh_ninst_appf --date 2100-02-01-00000
```

By default the script selects the latest restart date common to all ten
members for each site. The alternative `--date` selects a specific timestamp;
it skips sites with no matching members and errors on incomplete ensembles.
Each run writes a figure, a per-member bin table and a site summary alongside
the script; filenames identify the case suffix and selection. Restart dates
and paths are recorded in the bin table. The latest `ngc_lh_ninst` analysis
includes 16 sites, with restarts in 2100 or 2250; Xishuangbanna has no
available restart for this case. The separate 2100 `appf` analysis has 11 sites.

## Interpretation

- FATES bins **all vegetation PFTs** in canopy layer 1 by cohort height,
  weighted by `fates_cohort_area`. Cohorts in lower layers are excluded.
  Model fractions use the total patch area as denominator; patch area without
  layer-1 crowns is reported separately, not assigned a height.
- ECHOSAT is a distribution of 10 m pixel height predictions over the
  land-use input footprint, divided by valid observed area. No forest or land
  mask was used. Missing pixels are excluded, not treated as zero height.
- The curves do not have identical denominators or spatial support. FATES
  describes individual model cohorts, not 10 m satellite pixels. The
  observation is from 2020 and the model dates differ by site; the comparison
  is not a year-matched validation.
- Both datasets are read at 1 m and aggregated to `--bin-width` metre bins
  (default 4 m) for the figure and bin table; the width is part of the output
  filenames. FATES members are drawn as lines with points, coloured by their
  `fates_mort_ip_size_senescence` multiplier (from each member's `lnd_in`
  parameter file, relative to the default parameter file); empty bins are
  omitted from each line.
- A second figure (`*_height_cdf.png`) shows cumulative area fraction against
  height, built from the 1 m bins (uniform within each bin), so it does not
  depend on the plotted bin width. FATES area without layer-1 crowns is
  counted as 0 m there.
- The summary means use 1 m bin midpoints. The model mean is crown-area weighted
  and conditional on layer-1 crown area; its ensemble mean gives each member
  equal weight. The ECHOSAT mean includes every valid pixel. These means can
  therefore differ in their treatment of nonvegetated areas.

For focused checks, run:

```bash
python -m unittest discover -s experiments/NGC_calibration/ECHOSAT_structure -p 'test_*.py'
```
