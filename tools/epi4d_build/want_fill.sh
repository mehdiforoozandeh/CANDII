#!/bin/bash
# Source size of every copied bigWig that converter/want_sizes.tsv does not list yet (Nibi, run ON Nibi): one HEAD
# request to ChIP-Atlas per file, the Content-Length the Solar mirror itself checked against (its ledger column want).
#   want_fill.sh [max files, default 2000]
set -uo pipefail
R=/scratch/mforooz/epi4d_build; T=$R/converter/want_sizes.tsv; M=$R/from_solar/mirror_bw; MAX=${1:-2000}
UA="epi4d-build/1.0 (academic research mirror; ChIP-Atlas hg38 bigWig)"
touch $T; END=$(( $(date +%s) + ${FILL_SECONDS:-480} ))   # the cycle job has 20 min: stop filling after 8 min
comm -23 <(ls $M | sed -n 's/\.bw$//p' | sort) <(cut -f1 $T | sort -u) | head -n $MAX | while read -r s; do
  [ "$(date +%s)" -ge "$END" ] && break
  w=$(curl -sSIL -A "$UA" --max-time 10 "https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/$s.bw" | tr -d '\r' | \
      awk 'tolower($1)=="content-length:"{v=$2} END{print v}')
  [ -n "$w" ] && printf '%s\t%s\n' "$s" "$w" >> $T
done
echo "want_sizes: $(wc -l < $T) rows"
