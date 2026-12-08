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
CASE_SUFFIX=${CASE_SUFFIX:-sgp_fates}
BASEDIR=$NORESM/cime/scripts/singlepoints
STOP_N=5
STOP_OPTION=nyears
RESUBMIT=10
WALLCLOCK=02:20:00
HIST_FINCL1="'FATES_VEGC_SZPF', 'FATES_VEGC_APPF'"

# ---- FATES land use (make_lu.sh subsets these per site) ----
USE_LU=${USE_LU:-1}
LUDIR=/cluster/shared/noresm/inputdata/TRENDY2026/inputs/LU_files
LUH_SRC=$LUDIR/LUH3_timeseries_ai4pex_850-2024_f09_c261015.nc
LUPFT_SRC=$LUDIR/fates_landuse_pft_surfdata_0.9x1.25_c260803.nc
# use_fates_lupft needs use_fates_luh, use_fates_nocomp and use_fates_fixed_biogeog set explicitly
LU_NL=(
  "use_fates_lupft = .true."
  "use_fates_luh = .true."
  "use_fates_nocomp = .true."
  "use_fates_fixed_biogeog = .true."
  "fates_harvest_mode = 'luhdata_area'"
)

# ---- PPE ----
PARAMDIR=${PARAMDIR:-$HERE/params/ensemble}
PARAM_PREFIX=${PARAM_PREFIX:-ngc_lh}
PPEDIR=$NORESM/cime/scripts/ppe_NGC

[[ $CSV = /* ]] || CSV=$PWD/$CSV

# site names from the CSV (skips header, blank and # lines)
sites() {
  tail -n +2 "$CSV" | cut -d, -f1 | tr -d ' \r' | grep -v -e '^$' -e '^#'
}

base_case() { echo "$BASEDIR/${1}_${CASE_SUFFIX}"; }

# lu_file <site> luh|lupft
lu_file() { echo "$DATADIR/$1/fates_${2}_$1.nc"; }

# set_lu_nl <site> [nl_file]: write the land-use settings for <site> into nl_file
# (default ./user_nl_clm), replacing any old ones
set_lu_nl() {
  local site=$1 nl=${2:-user_nl_clm} line
  sed -i -E '/^ *(use_fates_lupft|use_fates_luh|use_fates_nocomp|use_fates_fixed_biogeog|fates_harvest_mode|fluh_timeseries|flandusepftdat) *=/d' "$nl"
  [[ $USE_LU == 1 ]] || return 0
  for line in "${LU_NL[@]}"; do echo "$line" >> "$nl"; done
  echo "fluh_timeseries = '$(lu_file "$site" luh)'" >> "$nl"
  echo "flandusepftdat = '$(lu_file "$site" lupft)'" >> "$nl"
}
