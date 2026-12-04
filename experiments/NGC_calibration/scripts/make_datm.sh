#!/bin/bash
# Subset CRUJRA forcing, domain and surface data for every site in the CSV.
# Don't run this while cases that use $DATADIR are running.
#
# Usage: ./make_datm.sh [sites.csv]
set -euo pipefail
CSV=${1:-}
source "$(dirname "$0")/../config.sh"

rm -f "$DATADIR"/.point_cache/*
python "$HERE/preprocess/subset_crujra_sites.py" "$CSV" --outdir "$DATADIR" \
  --datm-syr $SYR --datm-eyr $EYR --jobs 8 --create-surface --overwrite
