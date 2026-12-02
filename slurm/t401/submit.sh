#!/bin/bash
# t401: retrain the final miniCANDI recipe (rcp_combo_w2x_unet, 3 seeds) on the ENCODE-convention
# counts (tables eic_v1_3) and score it at the 256-region confirm set, as the t370 confirm did.
# The overlap-count arm is the t370 confirm itself (runs_rcp/rcp_combo_w2x_unet, eic_v1_2): the
# same kit RCP9 trains and scores here, so the tables and the average file are the only change.
# Run on the Fir login node (it only calls sbatch):
#
#   bash $KIT_NEW/slurm/t401/submit.sh            # DRY_RUN=1 prints the sbatch lines
#
# Chain: gate (rebuild the eic_v1_2 average, bit-exact against the file in use) and the eic_v1_3
# average and the eic_v1_3 eval set -> 3 training seeds -> per seed 8 predict shards -> metrics.
# Job ids go to $RUNS/jobs.tsv.
set -euo pipefail
ONION=/project/def-maxwl/mforooz/ONION
KIT_NEW=/project/def-maxwl/mforooz/onion_kit/T401
KIT=/project/def-maxwl/mforooz/onion_kit/RCP9
AUX=/scratch/mforooz/onion/aux
REF_AVG=$AUX/eic_v1_average.h5
T12=$ONION/tables/eic_v1_2
T13=$ONION/tables/eic_v1_3
EV12=$ONION/eval/eic_v1_2/evalset.json
EV13=$ONION/eval/eic_v1_3/evalset.json
CONFIG=$KIT_NEW/tools/minicandi/configs/recipe/t401/combo_w2x_ext.json
RUNS=$ONION/runs_t401/rcp_combo_w2x_unet_ext
STORE=/scratch/mforooz/onion/pred_store/runs_t401/rcp_combo_w2x_unet_ext/same_view
LOGS=$RUNS/logs
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649
COMMON=(--account=def-maxwl --parsable --exclude=$EXCL --nice=100 --gres=none --export=ALL)

for p in "$REF_AVG" "$T12/measurements.tsv" "$T13/measurements.tsv" "$EV12" "$CONFIG" \
         "$KIT/slurm/minicandi/train.sh" "$KIT_NEW/tools/minicandi/rebuild_average.py"; do
  [ -e "$p" ] || { echo "missing $p" >&2; exit 2; }
done
[ -e "$RUNS/jobs.tsv" ] && { echo "$RUNS/jobs.tsv exists: already submitted, never resubmit" >&2; exit 2; }
mkdir -p "$LOGS"
cd "$ONION"

sb() {  # sb <name> <sbatch args...>: submit, record, print the id
  local name=$1; shift
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "sbatch ${COMMON[*]} $*" >&2; echo "DRY_$name"; return; fi
  local id; id=$(sbatch "${COMMON[@]}" "$@")
  printf '%s\t%s\n' "$name" "$id" >> "$RUNS/jobs.tsv"
  echo "$id"
}

GATE=$(sb avg_gate --job-name=t401_avg_gate --time=12:00:00 --cpus-per-task=2 --mem=16000M \
  --output=$LOGS/%x_%j.out $KIT_NEW/slurm/onion_kit/run.sh $KIT_NEW \
  tools/minicandi/rebuild_average.py gate --reference $REF_AVG --tables $T12 \
  --out $AUX/t401_gate_eic_v1_2_average.h5)
AVG=$(sb avg_v1_3 --job-name=t401_avg_v1_3 --time=12:00:00 --cpus-per-task=2 --mem=16000M \
  --output=$LOGS/%x_%j.out $KIT_NEW/slurm/onion_kit/run.sh $KIT_NEW \
  tools/minicandi/rebuild_average.py build --reference $REF_AVG --tables $T13 \
  --out $AUX/eic_v1_3_average.h5)
EV=$(sb evalset --job-name=t401_evalset --time=01:00:00 --cpus-per-task=1 --mem=8000M \
  --output=$LOGS/%x_%j.out $KIT_NEW/slurm/onion_kit/run.sh $KIT_NEW \
  slurm/t401/retarget_evalset.py $EV12 $T13 $EV13)
EVC=$(sb evalset_check --job-name=t401_evalset_check --time=01:00:00 --cpus-per-task=1 --mem=8000M \
  --dependency=afterok:$EV --kill-on-invalid-dep=yes \
  --output=$LOGS/%x_%j.out $KIT_NEW/slurm/onion_kit/run.sh $KIT_NEW \
  tools/onion_eval/evalset.py check --evalset $EV13 --tables $T13)

for s in 0 1 2; do
  OUT=$RUNS/seed$s
  mkdir -p "$OUT/p256_sv"
  TR=$(sb train_s$s --job-name=t401_ext_s$s --time=16:00:00 --cpus-per-task=12 --mem=48000M \
    --dependency=afterok:$GATE:$AVG:$EVC --kill-on-invalid-dep=yes \
    --output=$OUT/train_%j.out $KIT/slurm/minicandi/train.sh $KIT $CONFIG $T13 $s $OUT cpu)
  PRED=()
  for i in 0 1 2 3 4 5 6 7; do
    export ONION_SHARD=$i/8
    PRED+=("$(sb predict_s${s}_$i --job-name=t401_ext_s$s --time=06:00:00 --cpus-per-task=8 \
      --mem=32000M --dependency=afterok:$TR --kill-on-invalid-dep=yes \
      --output=$OUT/p256_sv/predict_${i}of8_%j.out \
      $KIT/slurm/onion_eval/predict.sh $KIT $OUT $EV13 $STORE/seed$s/p256_sv)")
  done
  unset ONION_SHARD
  DEP=$(IFS=:; echo "${PRED[*]}")
  sb metrics_s$s --job-name=t401_ext_s$s --time=06:00:00 --cpus-per-task=16 --mem=64000M \
    --dependency=afterok:$DEP --kill-on-invalid-dep=yes --output=$OUT/p256_sv/metrics_%j.out \
    $KIT/slurm/onion_eval/score.sh $KIT $EV13 $OUT/p256_sv run $OUT > /dev/null
done
[ "${DRY_RUN:-0}" = 1 ] || cat "$RUNS/jobs.tsv"
