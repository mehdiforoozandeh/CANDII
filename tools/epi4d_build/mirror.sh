#!/bin/bash
# Epi4D step M: mirror ChIP-Atlas hg38 bigWig files. One SLURM array task = one chunk list of SRX ids.
#   mirror.sh <build dir>        (reads <build dir>/lists/mirror_<cluster>_<task>.txt)
# Each file is fetched to <id>.bw.part, checked against the HEAD Content-Length, then renamed.
# Skip-if-done: a file whose size equals its HEAD size is not fetched again. One ledger line per id.
set -uo pipefail
B=${1:?build dir}; CL=${E4_CLUSTER:?cluster}; T=${SLURM_ARRAY_TASK_ID:?array task}
L=$B/lists/mirror_${CL}_${T}.txt; D=$B/mirror/bw; G=$B/ledger/mirror; mkdir -p $D $G
UA="epi4d-build/1.0 (academic research mirror; ChIP-Atlas hg38 bigWig)"
U=https://chip-atlas.dbcls.jp/data/hg38/eachData/bw
while read -r id; do
  [ -n "$id" ] || continue
  t0=$(date +%s); want=""
  for k in 1 2 3; do
    want=$(curl -sSIL -A "$UA" --max-time 60 "$U/$id.bw" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v}') && [ -n "$want" ] && break; sleep 10; done
  have=$(stat -c %s "$D/$id.bw" 2>/dev/null || echo -1)
  if [ -n "$want" ] && [ "$have" = "$want" ]; then st=skip
  else st=fail
    for k in 1 2 3 4 5; do
      curl -sSfL -A "$UA" --retry 3 --max-time 3600 -C - -o "$D/$id.bw.part" "$U/$id.bw"
      got=$(stat -c %s "$D/$id.bw.part" 2>/dev/null || echo -1)
      if [ -n "$want" ] && [ "$got" = "$want" ]; then mv "$D/$id.bw.part" "$D/$id.bw"; st=ok; break; fi
      [ "$got" -gt "${want:-0}" ] 2>/dev/null && rm -f "$D/$id.bw.part"; sleep $((20*k)); done
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$st" "${want:-NA}" "$(stat -c %s "$D/$id.bw" 2>/dev/null || echo NA)" "$(( $(date +%s)-t0 ))" "$(date -u +%FT%TZ)" >> $G/${CL}_${T}.tsv
done < "$L"
