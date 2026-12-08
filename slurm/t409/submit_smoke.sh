#!/bin/bash
# t409 step 1 on Fir: the neighbour correlation table, then a 400-window timing smoke of each of
# the five fine-tune arms (afterok on the table). Run on a Fir login node:
#   bash /project/def-maxwl/mforooz/onion_kit/T409/slurm/t409/submit_smoke.sh
# Writes /scratch/mforooz/t409/JOBS.tsv; refuses to run twice.
set -euo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_1
EXCL=fc10713,fc10715,fc30238,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649
COMMON=(--account=def-maxwl --parsable --gres=none --exclude=$EXCL --export=ALL)
[ -e "$R/JOBS.tsv" ] && { echo "$R/JOBS.tsv exists: already submitted, never resubmit" >&2; exit 2; }
for p in "$TABLES/measurements.tsv" "$R/neighbors/ontology.tsv" \
         /project/def-maxwl/mforooz/ONION/runs_t401/rcp_combo_w2x_unet_ext/seed0/ckpt.pt \
         /scratch/mforooz/onion/aux/eic_v1_3_1_average.h5; do
  [ -e "$p" ] || { echo "missing $p" >&2; exit 2; }
done
mkdir -p "$R/logs" "$R/smoke"
cd "$R"
sb() { local name=$1; shift; local id; id=$(sbatch "${COMMON[@]}" "$@"); id=${id%%;*}
       printf '%s\t%s\n' "$name" "$id" >> "$R/JOBS.tsv"; echo "$id"; }
CORR=$(sb corr --job-name=t409_corr --time=03:00:00 --cpus-per-task=2 --mem=32000M \
  --output=$R/logs/%x_%j.out $KIT/slurm/onion_kit/run.sh $KIT \
  tools/t409/neighbors.py corr --tables $TABLES --out $R/neighbors/corr_eic_v1_3_1.tsv)
export EXTRA_TRAIN_ARGS="--max-windows 400"
for ARM in control early_emp early_onto mid_emp mid_onto; do
  OUT=$R/smoke/$ARM; mkdir -p "$OUT"
  sb smoke_$ARM --job-name=t409_smoke_$ARM --time=02:00:00 --cpus-per-task=12 --mem=48000M \
    --dependency=afterok:$CORR --kill-on-invalid-dep=yes --output=$OUT/train_%j.out \
    $KIT/slurm/minicandi/train.sh $KIT $KIT/tools/minicandi/configs/t409/$ARM.json $TABLES 0 $OUT cpu > /dev/null
done
cat "$R/JOBS.tsv"
