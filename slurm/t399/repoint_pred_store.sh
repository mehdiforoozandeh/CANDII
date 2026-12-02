#!/bin/bash
# t399: Fir /scratch for mforooz reached its file quota (997K of 1,000K files, 2026-12-02), so the
# prediction shards of submit_train.sh (store under /scratch/mforooz/onion/pred_store) cannot
# create their files. This cancels the 8 PENDING predict shards and the metrics job of seed 0 and
# submits them again, unchanged except that the store lives on /project. Training (the first job
# in jobs.tsv) keeps running; the new jobs depend on it. Run once on the Fir login node.
# Second use (suffix _project_notmp): the login shell exports TMPDIR=/scratch/mforooz/tmp (~/.bashrc),
# which --export=ALL carries into the job, and pip then fails on the scratch quota (seen on t401's
# shard 7968927: "Disk quota exceeded: /scratch/mforooz/tmp/pip-uninstall-..."). The jobs are now
# submitted with TMPDIR removed (env -u TMPDIR), so tools fall back to the node's local /tmp.
set -euo pipefail
ONION=/project/def-maxwl/mforooz/ONION
KIT=/project/def-maxwl/mforooz/onion_kit/T399
KIT_SCORE=/project/def-maxwl/mforooz/onion_kit/RCP9
EV13=$ONION/eval/eic_v1_3/evalset.json
RUNS=$ONION/runs_t399/rcp_combo_w2x_unet_ext_anchor
STORE=$ONION/pred_store_t399/rcp_combo_w2x_unet_ext_anchor/same_view
SEED=0
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649
COMMON=(--account=def-maxwl --parsable --exclude=$EXCL --nice=100 --gres=none --export=ALL)
SUF=${SUF:-_project_notmp}
grep -q "^predict_s0_0$SUF\b" "$RUNS/jobs.tsv" && { echo "already submitted with suffix $SUF; never resubmit" >&2; exit 2; }
PREV=${PREV:-_project}
TR=$(awk -F'\t' '$1 == "train_s0" {print $2}' "$RUNS/jobs.tsv")
OLD=$(awk -F'\t' -v p="$PREV" '$1 ~ "^(predict_s0_[0-7]|metrics_s0)" p "$" {print $2}' "$RUNS/jobs.tsv" | tr '\n' ' ')
for j in $OLD; do
  st=$(sacct -j "$j" -X -n --format=State | tr -d ' ')
  [ "$st" = PENDING ] || { echo "job $j is $st, not PENDING; stop" >&2; exit 2; }
done
scancel $OLD
printf '# %s cancelled (scratch file quota: store, then TMPDIR); store %s, TMPDIR unset\n' "$OLD" "$STORE" >> "$RUNS/jobs.tsv"
mkdir -p "$STORE/seed$SEED"
cd "$ONION"
OUT=$RUNS/seed$SEED
PRED=()
for i in 0 1 2 3 4 5 6 7; do
  export ONION_SHARD=$i/8
  id=$(env -u TMPDIR sbatch "${COMMON[@]}" --job-name=t399_anc_s$SEED --time=06:00:00 --cpus-per-task=8 \
    --mem=32000M --dependency=afterok:$TR --kill-on-invalid-dep=yes \
    --output=$OUT/p256_sv/predict_${i}of8_%j.out \
    $KIT/slurm/onion_eval/predict.sh $KIT $OUT $EV13 $STORE/seed$SEED/p256_sv)
  printf 'predict_s0_%s%s\t%s\n' "$i" "$SUF" "$id" >> "$RUNS/jobs.tsv"; PRED+=("$id")
done
unset ONION_SHARD
DEP=$(IFS=:; echo "${PRED[*]}")
id=$(env -u TMPDIR sbatch "${COMMON[@]}" --job-name=t399_anc_s$SEED --time=06:00:00 --cpus-per-task=16 --mem=64000M \
  --dependency=afterok:$DEP --kill-on-invalid-dep=yes --output=$OUT/p256_sv/metrics_%j.out \
  $KIT_SCORE/slurm/onion_eval/score.sh $KIT_SCORE $EV13 $OUT/p256_sv run $OUT)
printf 'metrics_s0%s\t%s\n' "$SUF" "$id" >> "$RUNS/jobs.tsv"
cat "$RUNS/jobs.tsv"
