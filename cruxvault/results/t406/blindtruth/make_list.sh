#!/bin/bash
# Build the job list on Nibi: set, track, bigWig, known d, known N. Run on Nibi.
set -euo pipefail
OUT=${1:?list path}
SYN=/scratch/maxwl/epi_imputation/data/synapse/blind_truth
SE=/scratch/maxwl/epi_imputation/s04/zenodo/blind_se_reprocessed
R=/project/def-maxwl/mforooz/EIC_REPRO/003_pipeline/results
: > "$OUT"
for f in "$SYN"/C*.bigwig; do t=$(basename "$f" .bigwig); printf 'moesm2\t%s\t%s\t-\t-\n' "$t" "$f" >> "$OUT"; done
for f in "$SE"/C*.bigwig; do t=$(basename "$f" .bigwig); printf 'se_zenodo\t%s\t%s\t-\t-\n' "$t" "$f" >> "$OUT"; done
for dir in "$R"/C*; do
  t=$(basename "$dir"); bw=$(ls "$dir"/macs2_signal_track*pval.signal.bigwig 2>/dev/null | head -1) || true
  [ -n "$bw" ] || continue
  d=$(grep -oE -- "--(fraglen|smooth-win) [0-9]+" "$dir/metadata.json" | head -1 | awk '{print $2}')
  n=$(basename "$bw" | grep -oE '\.[0-9]+M[._]' | head -1 | tr -dc 0-9)
  printf 'repro_known\t%s\t%s\t%s\t%s\n' "$t" "$bw" "${d:--}" "${n:+${n}000000}" >> "$OUT"
done
wc -l "$OUT"
