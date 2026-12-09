#!/bin/bash
# t408: Max's measurement-model v2 head (tools/minicandi/mm_head.py) trained on the t401 recipe and
# data (recipe/t401/combo_w2x_ext.json, tables eic_v1_3), scored as t401 was (256-region confirm
# set, same-view pass). The miniCANDI side is t401's own three seeds
# (runs_t401/rcp_combo_w2x_unet_ext); the head is the only difference.
# Kit T408 = kit RCP9 (which trained and scored t401) plus mm_head.py, mm_track_table.py and the
# t408 config: no file of RCP9 changes. Run on the Fir login node (it only calls sbatch):
#
#   bash $KIT/slurm/t408/submit.sh train          # side table, then 3 training seeds
#   bash $KIT/slurm/t408/submit.sh predict 0      # 8 predict shards + metrics for one seed
#   DRY_RUN=1 ...                                 # prints the sbatch lines
#
# Job ids go to $RUNS/jobs.tsv. A stage already recorded there is refused: never resubmit.
set -euo pipefail
ONION=/project/def-maxwl/mforooz/ONION
KIT=/project/def-maxwl/mforooz/onion_kit/T408
T13=$ONION/tables/eic_v1_3
EV13=$ONION/eval/eic_v1_3/evalset.json
BASE=$ONION/eval/eic_v1_3/baselines
CONFIG=$KIT/tools/minicandi/configs/t408/combo_w2x_ext_mm.json
RUNS=$ONION/runs_t408/rcp_combo_w2x_unet_ext_mm
TABLE=$ONION/runs_t408/mm_tracks_eic_v1_3.tsv
STORE=/scratch/mforooz/onion/pred_store/runs_t408/rcp_combo_w2x_unet_ext_mm/same_view
LOGS=$RUNS/logs
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649
COMMON=(--account=def-maxwl --parsable --exclude=$EXCL --nice=100 --gres=none --export=ALL)
STAGE=${1:?usage: submit.sh train | predict <seed>}

for p in "$T13/measurements.tsv" "$T13/ext.tsv" "$EV13" "$CONFIG" "$KIT/tools/minicandi/mm_head.py" \
         "$KIT/slurm/minicandi/train.sh" "$KIT/slurm/onion_eval/predict.sh" "$KIT/slurm/onion_eval/score.sh" "$BASE"; do
  [ -e "$p" ] || { echo "missing $p" >&2; exit 2; }
done
mkdir -p "$LOGS"
touch "$RUNS/jobs.tsv"
cd "$ONION"

sb() {  # sb <name> <sbatch args...>: submit, record, print the id
  local name=$1; shift
  if grep -q "^$name	" "$RUNS/jobs.tsv"; then echo "$name already submitted: never resubmit" >&2; exit 2; fi
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "sbatch ${COMMON[*]} $*" >&2; echo "DRY_$name"; return; fi
  local id; id=$(sbatch "${COMMON[@]}" "$@")
  printf '%s\t%s\n' "$name" "$id" >> "$RUNS/jobs.tsv"
  echo "$id"
}

if [ "$STAGE" = train ]; then
  TB=$(sb table --job-name=t408_table --time=00:30:00 --cpus-per-task=1 --mem=4000M \
    --output=$LOGS/%x_%j.out $KIT/slurm/onion_kit/run.sh $KIT \
    tools/minicandi/mm_track_table.py $T13 $TABLE)
  UT=$(sb unit_tests --job-name=t408_tests --time=00:30:00 --cpus-per-task=2 --mem=8000M \
    --output=$LOGS/%x_%j.out $KIT/slurm/onion_kit/run.sh $KIT \
    -m pytest -q tests/test_minicandi_mm_head.py)
  for s in 0 1 2; do
    OUT=$RUNS/seed$s
    mkdir -p "$OUT/p256_sv"
    sb train_s$s --job-name=t408_mm_s$s --time=10:00:00 --cpus-per-task=12 --mem=48000M \
      --dependency=afterok:$TB:$UT --kill-on-invalid-dep=yes \
      --output=$OUT/train_%j.out $KIT/slurm/minicandi/train.sh $KIT $CONFIG $T13 $s $OUT cpu >/dev/null
  done
elif [ "$STAGE" = predict ]; then
  s=${2:?seed}
  OUT=$RUNS/seed$s
  [ -e "$OUT/DONE" ] || { echo "$OUT/DONE missing: training of seed $s is not finished" >&2; exit 2; }
  PRED=()
  for i in 0 1 2 3 4 5 6 7; do
    export ONION_SHARD=$i/8
    PRED+=("$(sb predict_s${s}_$i --job-name=t408_mm_s$s --time=06:00:00 --cpus-per-task=8 \
      --mem=32000M --output=$OUT/p256_sv/predict_${i}of8_%j.out \
      $KIT/slurm/onion_eval/predict.sh $KIT $OUT $EV13 $STORE/seed$s/p256_sv)")
  done
  unset ONION_SHARD
  DEP=$(IFS=:; echo "${PRED[*]}")
  # two-step metrics, as t401's seeds were scored (t401 submit_twostep.sh): the store, then the
  # metrics phase with the reference terms of eval/eic_v1_3/baselines
  export ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$STORE/seed$s/p256_sv ONION_REFS_FROM=$BASE
  sb metrics_s$s --job-name=t408_mm_s$s --time=06:00:00 --cpus-per-task=16 --mem=128000M \
    --dependency=afterok:$DEP --kill-on-invalid-dep=yes --output=$OUT/p256_sv/metrics_%j.out \
    $KIT/slurm/onion_eval/score.sh $KIT $EV13 $OUT/p256_sv run $OUT > /dev/null
else
  echo "unknown stage $STAGE" >&2; exit 2
fi
[ "${DRY_RUN:-0}" = 1 ] || cat "$RUNS/jobs.tsv"
