#!/bin/bash
# build (if needed) and submit each ninst case for 100 years: 2 x 50-year segments
P=/cluster/work/users/rosief/noresm3_0_beta31a/cime/scripts/ppe_NGC
LOGDIR=/cluster/work/users/rosief/ngc_calibration_logs
mkdir -p "$LOGDIR" || exit 1
go() {
  local c=$P/${1}_ngc_lh_ninst
  cd $c || return
  if [[ $(./xmlquery BUILD_COMPLETE --value) != TRUE ]]; then
    ./case.build > "$LOGDIR/ninst_$1.build.log" 2>&1 || { echo "$1 BUILD FAILED"; return; }
  fi
  ./xmlchange STOP_OPTION=nyears,STOP_N=50,RESUBMIT=1,CONTINUE_RUN=FALSE,JOB_WALLCLOCK_TIME=10:00:00
  ./case.submit < /dev/null > "$LOGDIR/ninst_$1.submit.log" 2>&1 && echo "$1 submitted" || echo "$1 SUBMIT FAILED"
}
for s in "$@"; do go $s & done
wait
