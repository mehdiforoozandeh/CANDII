#!/bin/bash
# crux t407 retry 2 (plan t406, chunk P1): prediction and scoring of the trained sparse-input dropout
# run (Fir job 9110897, runs/sparse_dropout_r1/seed0) on the eic_v1_3_1 sparse eval set. Run ON FIR:
#
#   bash resubmit_dropout_predict.sh <kit_dir>        # kit: /scratch/mforooz/t406/P1/fir/kit_r1
#
# Why: predict 9110898 failed on every task. predict.py refuses an eval set whose tables_sha256
# (eic_v1_3, 8a1b1b32bed6) is not the run's tables (eic_v1_3_1, 8a81f8c7e960). The eval set here
# is /scratch/mforooz/t406/sparse_v131/evalset_sparse.json: the eic_v1_3 dense builder and
# arguments (tools/onion_eval/evalset.py build --n-regions 256 --n-fit-regions 16 --seed 0
# --strata eval/strata/masks.h5) on tables eic_v1_3_1, thinned by tools/t406/sparse_set.py with the
# S1 blind profile. Its 43 targets and kept inputs equal the eic_v1_3 sparse set's; only tables,
# tables_dir and tables_sha256 differ.
#
# Submits two chained jobs and prints "predict <id>" and "scorewrap <id>":
#   1. predict    the form of submit_dropout.sh (--array=0-24%12, 20 h, 8 CPUs, 32000M) into
#                 val_pred/sparse_dropout_seed0_sparse_v131
#   2. scorewrap  afterok predict: the frozen `run_score.sh submit` (ROOT=/scratch/mforooz/t406/entry,
#                 BOARD=validation, entry sparse_dropout_seed0_sparse_v131) over the 43 tracks
# Refuses when the prediction folder already holds DONE, or the run has no run.json. Never retrains.
set -euo pipefail
KIT="${1:?usage: resubmit_dropout_predict.sh <kit_dir>}"
R=/scratch/mforooz/t406/retrain_dropout
OUT=$R/runs/sparse_dropout_r1/seed0
PRED=$R/val_pred/sparse_dropout_seed0_sparse_v131
LOGS=$R/logs
V=/scratch/mforooz/t406/sparse_v131
EV=$V/evalset_sparse.json
ASSIGN=$V/build/assignment.tsv
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_1
FRAGLEN=/project/def-maxwl/mforooz/ONION/e2/eic_v1_fraglen.tsv
EROOT=/scratch/mforooz/t406/entry
ENTRY=$EROOT/sparse_dropout_seed0_sparse_v131
SCORER=/scratch/mforooz/t399/entry/code
COV=/scratch/mforooz/t399/entry/val_cov_ext.tsv
BAD=fc10713,fc10715,fc30238

[ -s "$EV" ] && [ -s "$ASSIGN" ] || { echo "missing eval set or assignment" >&2; exit 2; }
[ -s "$OUT/run.json" ] || { echo "$OUT/run.json missing: the run is not trained" >&2; exit 2; }
[ ! -e "$PRED/DONE" ] || { echo "$PRED/DONE exists: never resubmit" >&2; exit 2; }
mkdir -p "$PRED" "$LOGS" "$EROOT"
[ -e "$EROOT/code" ] || ln -s "$SCORER" "$EROOT/code"

P=$(sbatch --parsable --account=def-maxwl --gres=none --job-name=t407_dropout_pred_v131 \
      --time=20:00:00 --cpus-per-task=8 --mem=32000M --exclude=$BAD \
      --output="$LOGS/%x_%A_%a.out" --array=0-24%12 \
      "$KIT/slurm/minicandi/predict.sh" "$KIT" "$OUT" "$TABLES" "$EV" val "$PRED" cpu \
      --fraglen-table "$FRAGLEN")
P=${P%%;*}
echo "predict $P"

TRACKS=$(awk -F'\t' 'NR>1{printf "%s ", $1}' "$ASSIGN")
cat > "$V/score_wrapper.sh" <<EOF
#!/bin/bash
set -euo pipefail
test -f $PRED/DONE
ROOT=$EROOT BOARD=validation bash $SCORER/tools/t399/run_score.sh submit $PRED $COV $ENTRY $TRACKS
EOF
W=$(sbatch --parsable --account=def-maxwl --gres=none --job-name=t407_dropout_scorewrap_v131 \
      --dependency=afterok:$P --kill-on-invalid-dep=yes \
      --time=00:15:00 --cpus-per-task=1 --mem=2000M --exclude=$BAD \
      --output="$LOGS/%x_%j.out" "$V/score_wrapper.sh")
W=${W%%;*}
echo "scorewrap $W"
