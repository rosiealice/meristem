# Latest mortality canopy figures

Run `python analysis/plot_latest_mortality_crowns.py` from the experiment
directory to regenerate these figures. Each uses the latest available member
0001 restart across the baseline and APPF mortality cases; dates and case
names are listed in `index.csv`.

The title locations come from `analysis/canopy_site_locations.csv`, based on
the experiment's site lists. Coordinates for the regrowth sites are approximate
and have not been checked against tower metadata.

Rows show the five land-use labels. Within each row, patches are ordered by
no-competition PFT label, then by increasing age. Background colour indicates
the patch PFT label; rectangles indicate actual layer-1 cohort PFT, crown
area and height. Crown positions are schematic. Each row's horizontal scale
is a fraction of the full restart grid-cell area, including bare ground;
bare-ground patches are not shown as a land-use row.

The blue line is the crown-area-weighted mean height of layer-1 tree cohorts
within a patch. Pasture and cropland use the same 0–2 m height scale; the
script raises an error if a layer-1 cohort in either exceeds that limit.
Patch tables include ages, PFT labels, grid fractions and cohort counts.
