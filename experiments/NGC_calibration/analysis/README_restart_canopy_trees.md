# Animated canopy structure from FATES restarts

`plot_restart_canopy_trees.py` turns the FATES restart files in a run directory into a
looping GIF of the canopy at each site, plus a high-resolution PNG of the last restart.
It is the illustrated version of the layer-1 canopy plot from
[`plot_restart_canopy_gif.py`](plot_restart_canopy_gif.py): each cohort's crown box is
drawn as a row of trees.

![Ailaoshan canopy animation](figures/restart_canopy_trees/Ailaoshan_ngc_lh_1850extremes_member0001_canopy_trees.gif)

## What the figure shows

- **Rows** are the five land-use categories: primary, secondary, rangeland, pasture and
  cropland. Pasture and cropland use a 0–2 m height axis.
- **x-axis** is cumulative patch area as a fraction of the grid cell. Each patch is a
  column whose width is proportional to its area, shaded by its no-competition PFT. Within
  each land-use row, patches are ordered by PFT and then by age, youngest on the left.
- **Plants** are the canopy-layer-1 cohorts of each patch, placed side by side from
  shortest to tallest, so young trees are on the left both across and within patches:
  - The number of illustrated plants is `max(1, round(nplant / n_scale))`.
  - Each crown's width is the cohort crown area divided by that number, so together the
    crowns cover the cohort's crown area.
  - Each plant reaches the cohort height.
- **Shapes** by PFT (`fates_pftname` in the parameter file):

  | PFTs | Life form | Drawn as |
  |---|---|---|
  | 1, 4, 5, 6 | Broadleaf trees | Cloud-shaped crown on a brown trunk, crown over the top 55% of the height |
  | 2, 3 | Needleleaf trees | Three-tier conifer crown on a brown trunk, crown over the top 80% |
  | 7–11 | Shrubs | Cloud-shaped crown, as for broadleaf trees |
  | 12–15 | Grasses | Tufted sward from the ground to the cohort height |

- **Blue line**: the crown-area-weighted mean height of the layer-1 tree cohorts in each
  patch.
- **Fixed axes**: height limits, the x-axis and the PFT legend are computed across all
  restarts, so nothing jumps between frames. The restart date is shown top right.

## Usage

```bash
cd experiments/NGC_calibration/analysis

# One run directory
python plot_restart_canopy_trees.py \
    /cluster/work/users/rosief/noresm/Ailaoshan_ngc_lh_1850extremes_retry1/run

# Several run directories
python plot_restart_canopy_trees.py /path/to/case1/run /path/to/case2/run

# No arguments: every /cluster/work/users/rosief/noresm/*_ngc_lh_1850extremes_retry1/run
python plot_restart_canopy_trees.py
```

Run it with the system Python 3.10 (it needs `netCDF4`, `matplotlib`, `numpy` and
`Pillow`). Generating all sites takes a few minutes.

### Options

| Option | Default | Meaning |
|---|---|---|
| `--frame-ms` | 200 | Display time per restart in milliseconds, i.e. the animation speed. Every restart is one frame, so the loop length is the number of restarts × `--frame-ms`. Lower is faster; the minimum is 20. |
| `--n-scale` | 10 | Plants per illustrated tree. Raise it for fewer, wider trees; lower it for denser stands. |
| `--member` | 1 | Ensemble member (instance) whose restarts are used: `*.clm2_<member>.r.*.nc`. |
| `--dpi` | 80 | GIF resolution; the figure is 24 × 15 inches, so 80 gives 1920 × 1200 frames. |
| `--png-dpi` | 150 | Resolution of the last-restart PNG. |
| `--outdir` | `figures/restart_canopy_trees` | Output folder. |

To change the default speed permanently, edit `FRAME_MS` near the top of the script.
The shape constants (`CROWN_BASE`, `MAX_TRUNK`, `MIN_CROWN`, `CROWN_ALPHA`, `TRUNK`)
are there too.

## Outputs

For each case `<case>` and member `<mmmm>` in `--outdir`:

- `<case>_member<mmmm>_canopy_trees.gif`: looping animation of every restart.
- `<case>_member<mmmm>_canopy_trees_<YYYY-MM-DD>.png`: the last restart, for slides.

## Notes and caveats

- **Restart selection**: the script reads `<case>.clm2_<member>.r.<date>.nc` files in the
  run directory. For directories under `/cluster/work/users/rosief/noresm/<case>/run`, it
  also reads `/cluster/work/users/rosief/archive/<case>/rest/*/`. A settled run-directory
  file takes precedence when both contain the same date. Files modified in the last 2
  minutes are skipped because the model may still be writing them; re-run later to add
  new years. Run directories without restarts are skipped with a message.
- **Site name**: the site is matched from the case-name prefix against
  `canopy_site_locations.csv`, which also supplies the country and coordinates in the title.
- **Minimum crown width**: each illustrated crown is at least 1% of the x-axis range
  (`MIN_CROWN`). Very dense cohorts therefore get fewer trees than `nplant / n_scale`, so
  they stay legible. Crown area is still conserved.
- **Schematic only**: positions within a patch are schematic, and crown vertical depth is
  illustrative. FATES only fixes crown area and height here.
- Only canopy layer 1 is drawn; understorey cohorts are hidden.
- The tree shapes are drawn as matplotlib polygons, not taken from an icon library. This
  avoids extra dependencies and icon licence attribution, and keeps the shapes scalable.

## Related scripts

- [`plot_restart_canopy_gif.py`](plot_restart_canopy_gif.py): the same animation with
  plain cohort boxes; its loop lasts a fixed `--duration` (default 8 s) unless
  `--frame-ms` is given.
- [`plot_niwot_cohort_crowns.py`](plot_niwot_cohort_crowns.py): the static plot that both
  animations build on (`plot_area_proportional`).
- [`restart_crown_data.py`](restart_crown_data.py): restart reader.
- [`plot_restart_canopy_3d.py`](plot_restart_canopy_3d.py): 3D version. A log pile at
  the front of the secondary-forest strip illustrates `prod100c_g`, the 100-year wood
  product carbon pool. This value is for the **whole grid cell**, not just secondary
  forest. The label reports it in g C/m²; pile volume is proportional to the pool across
  each animation, with its display scale set separately for each site. A zero pool has
  no pile. If there is no secondary strip, the value is still shown in the label.
  The 3D PFT legend and floor labels use abbreviated names from
  [`default_fates_param.json`](../params/default_fates_param.json).
  The 3D script also requires PyVista and VTK.
- [`render_annual_canopies.sh`](render_annual_canopies.sh): Slurm wrapper used on
  9 December 2026 to render all 16 sites in 3D (about 25 minutes). On 10 December the
  same code ran many times slower because of shared-filesystem waits, mostly while
  importing PyVista/VTK; see the note at the top of the script.
