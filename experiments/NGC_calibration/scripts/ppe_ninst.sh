#!/bin/bash
# Multi-instance PPE: one case per site, running every parameter file as an instance
# (--ninst N --multi-driver) in a single job. Needs one build per site.
# On Betzy preproc this means 6 jobs of N cores instead of 6*N one-core jobs
# (preproc allows 12 running jobs per user).
#
# Usage:
#   ./ppe_ninst.sh create          create, set up and build one case per site
#   ./ppe_ninst.sh submit          submit cases not yet submitted
#   ./ppe_ninst.sh resubmit [N]    continue idle cases from their last restart, RESUBMIT=N
#   ./ppe_ninst.sh status          queue state and last CaseStatus entry per case
#   ./ppe_ninst.sh nl              rewrite per-instance fates_paramfile/land-use settings
#
# VARIANT=co2x2_cont creates a second ensemble per site, named <site>_ngc_lh_ninst_co2x2_cont: it restarts
# every instance from the 2100-01-01 restarts of the baseline <site>_ngc_lh_ninst case (hybrid run) and
# sets CCSM_CO2_PPMV=CO2_PPMV (default 734.0, twice the 367.0 ppm default). Run create, then submit.
#
# SITES="Hyytiala" limits the sites. FORCE=1 recreates/resubmits. USE_LU=0 turns land use off.
# 100-year settings: NINST_STOP_N (50), NINST_RESUBMIT (1), NINST_WALLCLOCK (10:00:00).
# Instance NNNN (user_nl_clm_NNNN) uses the NNNN-th parameter file in sorted order;
# see member_map.txt in each case directory.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
FORCE=${FORCE:-0}
# memory per task in GB for the preproc --mem request; single-site runs peak at ~6 GB
NINST_MEM_PER_TASK=${NINST_MEM_PER_TASK:-8}
# 100-year run: 50 years per segment, 2 segments, 10 h per job (overrides config.sh)
NINST_STOP_OPTION=${NINST_STOP_OPTION:-nyears}
NINST_STOP_N=${NINST_STOP_N:-50}
NINST_RESUBMIT=${NINST_RESUBMIT:-1}
NINST_WALLCLOCK=${NINST_WALLCLOCK:-10:00:00}
# VARIANT=co2x2_cont: restart from the baseline run at RESTART_DATE with CO2_PPMV (twice the 367.0 default)
VARIANT=${VARIANT:-}
RESTART_DATE=${RESTART_DATE:-2100-01-01}
CO2_PPMV=${CO2_PPMV:-734.0}

case_suffix() { [[ -z $VARIANT ]] && return 0; echo "_$VARIANT"; }
params() { ls "$PARAMDIR"/${PARAM_PREFIX}_[0-9]*.json; }
ppe_sites() { if [[ -n ${SITES:-} ]]; then printf '%s\n' $SITES; else sites; fi; }
case_of() { echo "$PPEDIR/${1}_${PARAM_PREFIX}_ninst$(case_suffix)"; }
baseline_case_of() { echo "$PPEDIR/${1}_${PARAM_PREFIX}_ninst"; }
in_queue() { squeue -h -u "$USER" -o %j | grep -qx "run.$(basename "$1")"; }

# per-instance user_nl_clm_NNNN: parameter file and land use; writes member_map.txt
write_nl() {
  local site=$1 i=0 f nl base_rundir
  : > member_map.txt
  if [[ $VARIANT == co2x2_cont ]]; then
    base_rundir=$(cd "$(baseline_case_of "$site")" && ./xmlquery RUNDIR --value)
  fi
  for f in $(params); do
    i=$((i + 1))
    nl=$(printf 'user_nl_clm_%04d' $i)
    sed -i '/^ *fates_paramfile/d' "$nl"
    echo "fates_paramfile = '$f'" >> "$nl"
    if [[ $VARIANT == co2x2_cont ]]; then
      sed -i '/^ *finidat/d' "$nl"
      echo "finidat = '$base_rundir/$(basename "$(baseline_case_of "$site")").clm2_$(printf '%04d' $i).r.$RESTART_DATE-00000.nc'" >> "$nl"
    fi
    set_lu_nl "$site" "$nl"
    printf '%04d %s\n' $i "$(basename "$f")" >> member_map.txt
  done
}

create() {
  local n site case_dir surf nl
  n=$(params | wc -l)
  mkdir -p "$PPEDIR"
  for site in $(ppe_sites); do
    case_dir=$(case_of "$site")
    if [[ -d $case_dir ]]; then
      if [[ $FORCE != 1 ]]; then echo "exists, skipping: $(basename "$case_dir")"; continue; fi
      rm -rf "$case_dir"
    fi
    echo "=== $(basename "$case_dir") ($n instances) ==="
    "$NORESM/cime/scripts/create_newcase" --case "$case_dir" --compset "$COMPSET" \
      --res CLM_USRDAT --machine betzy --project $PROJECT \
      --user-mods-dirs "$DATADIR/$site/user_mods" --run-unsupported \
      --handle-preexisting-dirs r --ninst $n --multi-driver < /dev/null
    (
      cd "$case_dir"
      ./xmlchange STOP_N=$NINST_STOP_N,STOP_OPTION=$NINST_STOP_OPTION,RESUBMIT=$NINST_RESUBMIT
      ./xmlchange CONTINUE_RUN=FALSE
      ./xmlchange JOB_WALLCLOCK_TIME=$NINST_WALLCLOCK
      ./xmlchange MEM_PER_TASK=$NINST_MEM_PER_TASK
      if [[ $VARIANT == co2x2_cont ]]; then
        base_rundir=$(cd "$(baseline_case_of "$site")" && ./xmlquery RUNDIR --value)
        ./xmlchange CCSM_CO2_PPMV=$CO2_PPMV
        ./xmlchange RUN_TYPE=hybrid,RUN_REFCASE=$(basename "$(baseline_case_of "$site")"),RUN_REFDATE=$RESTART_DATE
        ./xmlchange RUN_REFTOD=00000,RUN_REFDIR=$base_rundir
      fi
      ./case.setup
      for nl in user_nl_clm_[0-9]*; do
        if ! grep -q "^ *fsurdat" "$nl"; then
          surf=$(basename "$(ls "$DATADIR/$site"/surfdata_*.nc | head -n 1)")
          echo "fsurdat = '\$CLM_USRDAT_DIR/$surf'" >> "$nl"
        fi
        grep -q "^ *hist_fincl1" "$nl" || echo "hist_fincl1 = $HIST_FINCL1" >> "$nl"
      done
      write_nl "$site"
      ./case.build
    )
  done
}

update_nl() {
  local site case_dir
  for site in $(ppe_sites); do
    case_dir=$(case_of "$site")
    [[ -d $case_dir ]] || continue
    if in_queue "$case_dir"; then echo "queued/running, skipping: $(basename "$case_dir")"; continue; fi
    (cd "$case_dir" && write_nl "$site")
    echo "updated: $(basename "$case_dir")"
  done
}

submit() {
  local site case_dir
  for site in $(ppe_sites); do
    case_dir=$(case_of "$site")
    [[ -d $case_dir ]] || { echo "missing, run create first: $(basename "$case_dir")"; continue; }
    if [[ $FORCE != 1 ]] && grep -q "case.submit success" "$case_dir/CaseStatus" 2>/dev/null; then
      echo "already submitted: $(basename "$case_dir")"; continue
    fi
    echo "=== submitting $(basename "$case_dir") ==="
    (cd "$case_dir" && ./case.submit < /dev/null)
  done
}

resubmit() {
  local n=${1:-$NINST_RESUBMIT} site case_dir rundir
  for site in $(ppe_sites); do
    case_dir=$(case_of "$site")
    [[ -d $case_dir ]] || continue
    if in_queue "$case_dir"; then echo "still queued/running: $(basename "$case_dir")"; continue; fi
    rundir=$(cd "$case_dir" && ./xmlquery RUNDIR --value)
    echo "=== resubmitting $(basename "$case_dir") ==="
    (
      cd "$case_dir"
      if ls "$rundir"/rpointer.* >/dev/null 2>&1; then
        ./xmlchange CONTINUE_RUN=TRUE
      else
        ./xmlchange CONTINUE_RUN=FALSE
      fi
      ./xmlchange RESUBMIT=$n
      ./case.submit < /dev/null
    )
  done
}

status() {
  local site case_dir state last
  for site in $(ppe_sites); do
    case_dir=$(case_of "$site")
    if [[ ! -d $case_dir ]]; then
      state="not created"; last=""
    else
      if in_queue "$case_dir"; then state="in queue"; else state="idle"; fi
      last=$(grep -v -e '^ *-*$' "$case_dir/CaseStatus" 2>/dev/null | tail -n 1 | cut -c1-90)
    fi
    printf '%-32s %-11s %s\n' "$(basename "$case_dir")" "$state" "$last"
  done
}

case ${1:-} in
  create) create ;;
  nl) update_nl ;;
  submit) submit ;;
  resubmit) resubmit "${2:-}" ;;
  status) status ;;
  *) sed -n '2,21p' "$0"; exit 1 ;;
esac
