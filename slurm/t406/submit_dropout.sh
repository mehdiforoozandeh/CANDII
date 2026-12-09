#!/bin/bash
# crux t407 (plan t406, chunk P1): sparse-input dropout arm, seed 0, on Fir. Run ON FIR from the
# frozen kit (cruxvault/results/t407/runall.sh calls it):
#
#   bash $KIT/slurm/t406/submit_dropout.sh $KIT
#
# Submits three chained jobs and prints "train <id>", "predict <id>", "scorewrap <id>":
#   1. train      the form of Fir job 7968905 (t401 seed 0: 12 CPUs, 48000M, 16 h, CPU, no evalset),
#                 tables eic_v1_3_1
#                 with config tools/minicandi/configs/t406/combo_w2x_ext_sparse_dropout.json
#   2. predict    afterok train: the t406 S1 prediction form (job 9056555: --array=0-24%12, 20 h,
#                 8 CPUs, 32000M) on the thinned eval set /scratch/mforooz/t406/sparse/evalset_sparse.json
#   3. scorewrap  afterok predict: the frozen `run_score.sh submit` (ROOT=/scratch/mforooz/t406/entry,
#                 BOARD=validation, entry sparse_dropout_seed0_sparse) over the 43 tracks of the
#                 sparse set, as S1's job 9056557
# Refuses to run when the training output already holds run.json (never resubmit).
# Retry 1 (2026-12-08): attempt 0 (9097746) failed on the eic_v1_3 Average, which sums the
# defective t403 rows that main's dataset drops. Retry 1 trains and predicts on tables eic_v1_3_1
# with the eic_v1_3_1 Average, into runs/sparse_dropout_r1 (attempt 0's folder is left as it is).
set -euo pipefail
KIT="${1:?usage: submit_dropout.sh <kit_dir>}"
R=/scratch/mforooz/t406/retrain_dropout
OUT=$R/runs/sparse_dropout_r1/seed0
PRED=$R/val_pred/sparse_dropout_seed0_sparse
LOGS=$R/logs
EV=/scratch/mforooz/t406/sparse/evalset_sparse.json
ASSIGN=/scratch/mforooz/t406/sparse/assignment.tsv
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_1
CONFIG=$KIT/tools/minicandi/configs/t406/combo_w2x_ext_sparse_dropout.json
FRAGLEN=/project/def-maxwl/mforooz/ONION/e2/eic_v1_fraglen.tsv
EROOT=/scratch/mforooz/t406/entry
ENTRY=$EROOT/sparse_dropout_seed0_sparse
SCORER=/scratch/mforooz/t399/entry/code
COV=/scratch/mforooz/t399/entry/val_cov_ext.tsv
BAD=fc10713,fc10715,fc30238

[ -f "$CONFIG" ] && [ -s "$EV" ] && [ -s "$ASSIGN" ] || { echo "missing config, eval set or assignment" >&2; exit 2; }
[ ! -e "$OUT/run.json" ] || { echo "$OUT/run.json exists: never resubmit" >&2; exit 2; }
mkdir -p "$OUT" "$LOGS" "$EROOT"
[ -e "$EROOT/code" ] || ln -s "$SCORER" "$EROOT/code"

T=$(sbatch --parsable --account=def-maxwl --gres=none --export=ALL --job-name=t407_dropout_s0 \
      --time=16:00:00 --cpus-per-task=12 --mem=48000M --exclude=$BAD \
      --output="$OUT/train_%j.out" \
      "$KIT/slurm/minicandi/train.sh" "$KIT" "$CONFIG" "$TABLES" 0 "$OUT" cpu)
T=${T%%;*}
echo "train $T"

P=$(sbatch --parsable --account=def-maxwl --gres=none --job-name=t407_dropout_pred \
      --dependency=afterok:$T --kill-on-invalid-dep=yes \
      --time=20:00:00 --cpus-per-task=8 --mem=32000M --exclude=$BAD \
      --output="$LOGS/%x_%A_%a.out" --array=0-24%12 \
      "$KIT/slurm/minicandi/predict.sh" "$KIT" "$OUT" "$TABLES" "$EV" val "$PRED" cpu \
      --fraglen-table "$FRAGLEN")
P=${P%%;*}
echo "predict $P"

TRACKS=$(awk -F'\t' 'NR>1{printf "%s ", $1}' "$ASSIGN")
cat > "$R/score_wrapper.sh" <<EOF
#!/bin/bash
set -euo pipefail
test -f $PRED/DONE
ROOT=$EROOT BOARD=validation bash $SCORER/tools/t399/run_score.sh submit $PRED $COV $ENTRY $TRACKS
EOF
W=$(sbatch --parsable --account=def-maxwl --gres=none --job-name=t407_dropout_scorewrap \
      --dependency=afterok:$P --kill-on-invalid-dep=yes \
      --time=00:15:00 --cpus-per-task=1 --mem=2000M --exclude=$BAD \
      --output="$LOGS/%x_%j.out" "$R/score_wrapper.sh")
W=${W%%;*}
echo "scorewrap $W"
