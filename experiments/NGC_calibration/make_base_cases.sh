#!/bin/bash
# Create, set up and build one baseline FATES case per site in the CSV.
# The PPE (ppe.sh) clones these cases and reuses their executable.
#
# Usage: ./make_base_cases.sh [sites.csv]
#        SUBMIT=1 ./make_base_cases.sh [sites.csv]   also submit the baseline runs
set -euo pipefail
CSV=${1:-}
source "$(dirname "$0")/config.sh"
SUBMIT=${SUBMIT:-0}

mkdir -p "$BASEDIR"
cd "$NORESM/cime/scripts"
# read sites on fd 3 so create_newcase/case.* can't swallow the list from stdin
while read -r -u 3 site; do
  case_dir=$(base_case "$site")
  echo "=== $(basename "$case_dir") ==="
  rm -rf "$case_dir"
  # r = replace bld/run dirs left over from a previous case of the same name
  ./create_newcase --case "$case_dir" --compset "$COMPSET" \
    --res CLM_USRDAT --machine betzy --project $PROJECT \
    --user-mods-dirs "$DATADIR/$site/user_mods" --run-unsupported \
    --handle-preexisting-dirs r
  (
    cd "$case_dir"
    ./xmlchange STOP_N=$STOP_N,STOP_OPTION=$STOP_OPTION,RESUBMIT=$RESUBMIT
    ./xmlchange JOB_WALLCLOCK_TIME=$WALLCLOCK

    # create_user_mods already sets fsurdat; add it only if missing
    if ! grep -q "^ *fsurdat" user_nl_clm; then
      surf=$(basename "$(ls "$DATADIR/$site"/surfdata_*.nc | head -n 1)")
      echo "fsurdat = '\$CLM_USRDAT_DIR/$surf'" >> user_nl_clm
    fi
    echo "hist_fincl1 = $HIST_FINCL1" >> user_nl_clm

    ./case.setup
    ./case.build
    if [[ $SUBMIT == 1 ]]; then
      ./case.submit
    fi
  )
done 3< <(sites)
