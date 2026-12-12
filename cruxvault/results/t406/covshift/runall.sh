#!/bin/bash
# t406 CS covariate-shift audit. Rebuilds this folder:   bash runall.sh
# No arguments. Skips when covshift_targets.tsv exists. Reads metadata only (measurements.tsv rows,
# eval set input lists, covariates.json); opens no count, signal or truth file. Last line: WROTE <n> rows.
#   training rows + validation targets/inputs: Fir tables eic_v1_3 (the t401 run's training tables,
#     run.json `tables`, sha256 8a1b1b32bed6) and eval/eic_v1_3/evalset.json (split val)
#   blind targets/inputs: Nibi tables eic_v1_3_blind_t399_cap50M and eval_tv_cap50M/evalset_blind.json,
#     the exact arguments of the blind prediction array 29501961 (sacct SubmitLine)
# ssh exit 69 or 255 means the tunnel is down: run `hpc up <cluster>`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
TOOL="$REPO/tools/t406/covshift.py"
if [ -s covshift_targets.tsv ]; then
  echo "WROTE $(($(wc -l < covshift_targets.tsv) - 1)) rows"; exit 0
fi
FIR=/project/6014832/mforooz/ONION
NIBI=/scratch/mforooz/t399/blind
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
ssh -o BatchMode=yes fir "python3 - extract --tables $FIR/tables/eic_v1_3 --evalset $FIR/eval/eic_v1_3/evalset.json --split val --with-train" < "$TOOL" > "$TMP/fir.tsv" 2>/dev/null
ssh -o BatchMode=yes nibi "python3 - extract --tables $NIBI/tables/eic_v1_3_blind_t399_cap50M --evalset $NIBI/eval_tv_cap50M/evalset_blind.json --split blind" < "$TOOL" > "$TMP/blind.tsv" 2>/dev/null
ssh -o BatchMode=yes fir "cat $FIR/tables/eic_v1_3/covariates.json" > "$TMP/covariates.json" 2>/dev/null
head -1 "$TMP/fir.tsv" > "$TMP/train.tsv"; awk -F'\t' 'NR>1 && $1=="train"' "$TMP/fir.tsv" >> "$TMP/train.tsv"
head -1 "$TMP/fir.tsv" > "$TMP/val.tsv";   awk -F'\t' 'NR>1 && $1=="val"'   "$TMP/fir.tsv" >> "$TMP/val.tsv"
PYTHONPATH="$REPO/src" "$PY" "$TOOL" summarize --train "$TMP/train.tsv" --val "$TMP/val.tsv" \
  --blind "$TMP/blind.tsv" --covariates "$TMP/covariates.json" --out .
