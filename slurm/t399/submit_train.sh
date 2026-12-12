#!/bin/bash
# t399 (h99): train the Average-anchored miniCANDI (one seed) on the ENCODE-convention counts
# (tables eic_v1_3) with the budget and chain of one t401 seed, and score it on the same 256-region
# validation eval set. Only the config differs from t401: avg_anchor true, avg_dropout 0.3.
# Train and predict run kit T399 (this branch); metrics run kit RCP9's scorer, as t401's do.
# Run on the Fir login node (it only calls sbatch):  bash $KIT/slurm/t399/submit_train.sh
# DRY_RUN=1 prints the sbatch lines. Job ids go to $RUNS/jobs.tsv; never resubmit.
set -euo pipefail
ONION=/project/def-maxwl/mforooz/ONION
KIT=/project/def-maxwl/mforooz/onion_kit/T399
KIT_SCORE=/project/def-maxwl/mforooz/onion_kit/RCP9
T13=$ONION/tables/eic_v1_3
EV13=$ONION/eval/eic_v1_3/evalset.json
CONFIG=$KIT/tools/minicandi/configs/t399/combo_w2x_ext_anchor.json
RUNS=$ONION/runs_t399/rcp_combo_w2x_unet_ext_anchor
STORE=/scratch/mforooz/onion/pred_store/runs_t399/rcp_combo_w2x_unet_ext_anchor/same_view
SEED=0
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649
COMMON=(--account=def-maxwl --parsable --exclude=$EXCL --nice=100 --gres=none --export=ALL)
for p in "$T13/measurements.tsv" "$EV13" "$CONFIG" /scratch/mforooz/onion/aux/eic_v1_3_average.h5; do
  [ -e "$p" ] || { echo "missing $p" >&2; exit 2; }
done
[ -e "$RUNS/jobs.tsv" ] && { echo "$RUNS/jobs.tsv exists: already submitted, never resubmit" >&2; exit 2; }
mkdir -p "$RUNS"
cd "$ONION"
sb() {
  local name=$1; shift
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "sbatch ${COMMON[*]} $*" >&2; echo "DRY_$name"; return; fi
  local id; id=$(sbatch "${COMMON[@]}" "$@")
  printf '%s\t%s\n' "$name" "$id" >> "$RUNS/jobs.tsv"
  echo "$id"
}
OUT=$RUNS/seed$SEED
mkdir -p "$OUT/p256_sv"
TR=$(sb train_s$SEED --job-name=t399_anc_s$SEED --time=16:00:00 --cpus-per-task=12 --mem=48000M \
  --output=$OUT/train_%j.out $KIT/slurm/minicandi/train.sh $KIT $CONFIG $T13 $SEED $OUT cpu)
PRED=()
for i in 0 1 2 3 4 5 6 7; do
  export ONION_SHARD=$i/8
  PRED+=("$(sb predict_s${SEED}_$i --job-name=t399_anc_s$SEED --time=06:00:00 --cpus-per-task=8 \
    --mem=32000M --dependency=afterok:$TR --kill-on-invalid-dep=yes \
    --output=$OUT/p256_sv/predict_${i}of8_%j.out \
    $KIT/slurm/onion_eval/predict.sh $KIT $OUT $EV13 $STORE/seed$SEED/p256_sv)")
done
unset ONION_SHARD
DEP=$(IFS=:; echo "${PRED[*]}")
sb metrics_s$SEED --job-name=t399_anc_s$SEED --time=06:00:00 --cpus-per-task=16 --mem=64000M \
  --dependency=afterok:$DEP --kill-on-invalid-dep=yes --output=$OUT/p256_sv/metrics_%j.out \
  $KIT_SCORE/slurm/onion_eval/score.sh $KIT_SCORE $EV13 $OUT/p256_sv run $OUT > /dev/null
[ "${DRY_RUN:-0}" = 1 ] || cat "$RUNS/jobs.tsv"
