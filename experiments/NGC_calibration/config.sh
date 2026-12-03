# Shared settings for make_datm.sh, make_base_cases.sh and ppe.sh (sourced, not run).
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# ---- sites and forcing ----
CSV=${CSV:-$HERE/sites.csv}
SYR=1940
EYR=1960
DATADIR=/cluster/work/users/rosief/subset_crujra

# ---- model and cases ----
NORESM=/cluster/work/users/rosief/noresm3_0_beta31a
PROJECT=nn2345k
COMPSET=2000_DATM%CRUJRA2024b_CLM60%FATES_SICE_SOCN_SROF_SGLC_SWAV
CASE_SUFFIX=sgp_fates
BASEDIR=$NORESM/cime/scripts/singlepoints
STOP_N=5
STOP_OPTION=nyears
RESUBMIT=10
WALLCLOCK=02:20:00
HIST_FINCL1="'FATES_VEGC_SZPF', 'FATES_VEGC_APPF'"

# ---- PPE ----
PARAMDIR=$HERE/output_LH
PARAM_PREFIX=ngc_lh
PPEDIR=$NORESM/cime/scripts/ppe_NGC

[[ $CSV = /* ]] || CSV=$PWD/$CSV

# site names from the CSV (skips header, blank and # lines)
sites() {
  tail -n +2 "$CSV" | cut -d, -f1 | tr -d ' \r' | grep -v -e '^$' -e '^#'
}

base_case() { echo "$BASEDIR/${1}_${CASE_SUFFIX}"; }
