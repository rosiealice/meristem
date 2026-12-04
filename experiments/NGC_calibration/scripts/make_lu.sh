#!/bin/bash
# Extract the nearest gridcell of the global FATES land-use files (LUH_SRC, LUPFT_SRC
# in config.sh) for every site in the CSV, into $DATADIR/<site>/.
# CTSM reads these files on the model grid, so single-point runs need per-site files.
#
# Usage: ./make_lu.sh [sites.csv]
set -euo pipefail
CSV=${1:-}
source "$(dirname "$0")/../config.sh"
module load NCO/5.1.9-iomkl-2022a >/dev/null 2>&1

while read -r -u 3 site lat lon; do
  # source files are on 0..360 longitudes; a decimal point makes ncks pick the nearest coordinate
  lon=$(awk -v x="$lon" 'BEGIN{x=(x<0)?x+360:x; printf "%.4f", x}')
  lat=$(awk -v x="$lat" 'BEGIN{printf "%.4f", x}')
  out=$DATADIR/$site
  mkdir -p "$out"
  echo "=== $site ($lat, $lon) $(date +%T) ==="
  for pair in "$LUH_SRC:$(lu_file "$site" luh)" "$LUPFT_SRC:$(lu_file "$site" lupft)"; do
    src=${pair%%:*}; dst=${pair#*:}
    tmp=$dst.tmp
    ncks -O -d lat,$lat -d lon,$lon "$src" "$tmp"
    mv -f "$tmp" "$dst"
    echo "  $(basename "$dst") $(date +%T)"
  done
done 3< <(tail -n +2 "$CSV" | tr -d ' \r' | grep -v -e '^$' -e '^#' | tr ',' ' ')
