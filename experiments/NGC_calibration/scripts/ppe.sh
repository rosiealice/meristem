#!/bin/bash
# Parameter perturbation ensemble: one case per (site, parameter file).
# Each case is a --keepexe clone of the site's baseline case (make_base_cases.sh),
# so nothing is rebuilt.
#
# Usage:
#   ./ppe.sh create            clone a case for every site x member
#   ./ppe.sh submit            submit every case that has not been submitted yet
#   ./ppe.sh resubmit [N]      continue every case that is not queued/running,
#                              from its last restart, with RESUBMIT=N (default from config.sh)
#   ./ppe.sh status            one line per case: queue state and last CaseStatus entry
#   ./ppe.sh nl                rewrite fates_paramfile and land-use settings (config.sh)
#                              in user_nl_clm of existing cases that are not queued
#
# Limit to some sites/members with e.g. SITES="Hyytiala Hurdal" MEMBERS="0000 0001" ./ppe.sh submit
# FORCE=1 ./ppe.sh create      delete and recreate existing cases
# FORCE=1 ./ppe.sh submit      submit even if already submitted
# USE_LU=0 ./ppe.sh create|nl  no FATES land use
set -euo pipefail
source "$(dirname "$0")/../config.sh"
FORCE=${FORCE:-0}

members() {
  if [[ -n ${MEMBERS:-} ]]; then
    for m in $MEMBERS; do echo "$PARAMDIR/${PARAM_PREFIX}_$m.json"; done
  else
    ls "$PARAMDIR"/${PARAM_PREFIX}_[0-9]*.json
  fi
}

ppe_sites() {
  if [[ -n ${SITES:-} ]]; then printf '%s\n' $SITES; else sites; fi
}

# prints "site param_file case_dir" for every PPE member, site by site
ppe_cases() {
  local site f
  for site in $(ppe_sites); do
    for f in $(members); do
      echo "$site $f $PPEDIR/${site}_$(basename "$f" .json)"
    done
  done
}

in_queue() {
  squeue -h -u "$USER" -o %j | grep -qx "run.$(basename "$1")"
}

# member's parameter file and the site's land-use settings, in ./user_nl_clm
member_nl() {
  sed -i '/^ *fates_paramfile/d' user_nl_clm
  echo "fates_paramfile = '$2'" >> user_nl_clm
  set_lu_nl "$1"
}

# re-apply member_nl to existing cases (user_nl_clm changes need no setup or build)
update_nl() {
  local site f case_dir
  while read -r -u 3 site f case_dir; do
    [[ -d $case_dir ]] || continue
    if in_queue "$case_dir"; then
      echo "queued/running, skipping: $(basename "$case_dir")"; continue
    fi
    (cd "$case_dir" && member_nl "$site" "$f")
    echo "updated: $(basename "$case_dir")"
  done 3< <(ppe_cases)
}

create() {
  mkdir -p "$PPEDIR"
  local site f case_dir base
  while read -r -u 3 site f case_dir; do
    base=$(base_case "$site")
    if [[ ! -f $f ]]; then
      echo "ERROR: missing parameter file $f" >&2; exit 1
    fi
    if [[ $(cd "$base" && ./xmlquery BUILD_COMPLETE --value) != TRUE ]]; then
      echo "ERROR: $base is not built; run make_base_cases.sh first" >&2; exit 1
    fi
    if [[ -d $case_dir ]]; then
      if [[ $FORCE != 1 ]]; then
        echo "exists, skipping: $(basename "$case_dir")"; continue
      fi
      rm -rf "$case_dir"
    fi
    echo "=== $(basename "$case_dir") ==="
    "$NORESM/cime/scripts/create_clone" --case "$case_dir" --clone "$base" --keepexe
    (
      cd "$case_dir"
      # start from scratch even if the baseline has already run
      ./xmlchange CONTINUE_RUN=FALSE,RESUBMIT=$RESUBMIT
      member_nl "$site" "$f"
      ./case.setup --reset
      ./xmlchange BUILD_COMPLETE=TRUE
    )
  done 3< <(ppe_cases)
}

submit() {
  local site f case_dir
  while read -r -u 3 site f case_dir; do
    if [[ ! -d $case_dir ]]; then
      echo "missing, run create first: $(basename "$case_dir")"; continue
    fi
    if [[ $FORCE != 1 ]] && grep -q "case.submit success" "$case_dir/CaseStatus" 2>/dev/null; then
      echo "already submitted: $(basename "$case_dir")"; continue
    fi
    echo "=== submitting $(basename "$case_dir") ==="
    (cd "$case_dir" && ./case.submit)
  done 3< <(ppe_cases)
}

resubmit() {
  local n=${1:-$RESUBMIT} site f case_dir rundir
  while read -r -u 3 site f case_dir; do
    [[ -d $case_dir ]] || continue
    if in_queue "$case_dir"; then
      echo "still queued/running: $(basename "$case_dir")"; continue
    fi
    rundir=$(cd "$case_dir" && ./xmlquery RUNDIR --value)
    echo "=== resubmitting $(basename "$case_dir") ==="
    (
      cd "$case_dir"
      # continue from the last restart if there is one, otherwise start again
      if ls "$rundir"/rpointer.* >/dev/null 2>&1; then
        ./xmlchange CONTINUE_RUN=TRUE
      else
        ./xmlchange CONTINUE_RUN=FALSE
      fi
      ./xmlchange RESUBMIT=$n
      ./case.submit
    )
  done 3< <(ppe_cases)
}

status() {
  local site f case_dir state last
  while read -r -u 3 site f case_dir; do
    if [[ ! -d $case_dir ]]; then
      state="not created"; last=""
    else
      if in_queue "$case_dir"; then state="in queue"; else state="idle"; fi
      last=$(grep -v -e '^ *-*$' "$case_dir/CaseStatus" 2>/dev/null | tail -n 1 | cut -c1-90)
    fi
    printf '%-32s %-11s %s\n' "$(basename "$case_dir")" "$state" "$last"
  done 3< <(ppe_cases)
}

case ${1:-} in
  create) create ;;
  nl) update_nl ;;
  submit) submit ;;
  resubmit) resubmit "${10:-}" ;;
  status) status ;;
  *) sed -n '2,18p' "$0"; exit 1 ;;
esac
