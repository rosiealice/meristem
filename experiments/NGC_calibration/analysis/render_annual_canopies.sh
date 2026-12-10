#!/bin/bash
# Slurm wrapper used on Betzy on 9 December 2026 (job 1876742) to render the
# 3D restart canopy GIFs for all 16 NGC sites. Submitted from the repository root with:
#
#   sbatch --job-name=canopy-3d-refresh --partition=preproc --account=nn2345k \
#       --cpus-per-task=2 --mem=16G --time=10:00:00 \
#       experiments/NGC_calibration/analysis/render_annual_canopies.sh 3d \
#       /cluster/work/users/rosief/noresm/<Site>_ngc_lh_1850extremes_retry1/run ...
#
# The 3d stage renders the sites one after another. On 9 December all 16 took about
# 25 minutes on b5201. NOTE: on 10 December the same script and code ran many times
# slower (one site took 30-50 minutes). Profiling showed the time was spent waiting on
# the shared /cluster filesystem, mostly while importing PyVista/VTK, not in reading
# restarts or rendering, so expect run times to depend on filesystem load.
set -euo pipefail

analysis=/cluster/work/users/rosief/git/meristem/experiments/NGC_calibration/analysis
python=/cluster/software/Python/3.10.4-GCCcore-11.3.0/bin/python
stage=$1
shift
cd "$analysis"
export MPLBACKEND=Agg
export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=2

case "$stage" in
    3d)
        "$python" plot_restart_canopy_3d.py "$@"
        ;;
    crowns)
        "$python" plot_restart_canopy_gif.py "$@"
        "$python" - "$@" <<'PY'
import subprocess
import sys
from pathlib import Path

from plot_latest_mortality_crowns import LOCATIONS, read_site_locations
from plot_restart_canopy_gif import find_restarts, site_for_case

locations = read_site_locations(LOCATIONS)
for directory in sys.argv[1:]:
    case, restarts = find_restarts(Path(directory), 1)
    if not restarts:
        raise RuntimeError(f"No settled member 0001 restarts in {directory}")
    site = site_for_case(case, locations)
    subprocess.run([
        sys.executable, "plot_niwot_cohort_crowns.py",
        "--site", site, "--restart", str(restarts[-1][1]),
        "--stacked", "--layer-mean", "--land-use", "--area-proportional",
        "--pft-background", "--all-cohorts", "--slide", "--all-land-use",
        "--top-layer-only", "--group-pft",
    ], check=True)
PY
        ;;
    trees)
        "$python" plot_restart_canopy_trees.py "$@"
        ;;
    *)
        echo "Unknown render stage: $stage" >&2
        exit 1
        ;;
esac
