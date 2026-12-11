#!/bin/bash
# t409 late-fusion tuning on the pilot chromosomes (chr1, chr8, chr21), ontology pool, sparse set.
# PI 2026-12-11: exploratory stage, pilot chromosomes only. Predictions and blends only, no training.
#   (1) blend weight of the control: 0, 0.25, 0.375, 0.625, 0.75 (0.5 is the first pass), on the
#       first pass's regression (k = 5 nearest cells);
#   (2) no-neighbour ablation: the regression without the nearest-cell features (same_cell_average),
#       blended at 0.5, to test whether the gain comes from the cross-cell neighbours;
#   (3) neighbour count k = 2 and k = 10: the regression rerun, blended at 0.5.
#   bash $KIT/slurm/t409/submit_late_sweep.sh
# Appends to JOBS.tsv; refuses to run twice.
set -euo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
S=$R/sweep
BASE=$R/late/ontology/pred
EXCL=fc10713,fc10715,fc30238,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc20603,fc30522,fc20632
grep -q '^sweep_' "$R/JOBS.tsv" && { echo "sweep already submitted; never resubmit" >&2; exit 2; }
[ "$(ls $BASE/full/counts/*.h5 | wc -l)" = 41 ] || { echo "first-pass regression outputs missing" >&2; exit 2; }
mkdir -p "$S/logs"
cd "$R"
sb() { local name=$1; shift; local id
       id=$(sbatch --account=def-maxwl --parsable --gres=none --export=ALL --exclude=$EXCL "$@"); id=${id%%;*}
       printf '%s\t%s\n' "$name" "$id" >> "$R/JOBS.tsv"; echo "$id"; }
for W in 0 0.25 0.375 0.625 0.75; do
  sb sweep_score_k5_w$W --job-name=t409_sw_k5_w$W --time=02:00:00 --cpus-per-task=2 --mem=32000M \
    --output=$S/logs/%x_%j.out $KIT/slurm/t409/sweep_score_job.sh k5_w$W $BASE/full $W >/dev/null
done
sb sweep_score_noneigh_w0.5 --job-name=t409_sw_noneigh --time=02:00:00 --cpus-per-task=2 --mem=32000M \
  --output=$S/logs/%x_%j.out $KIT/slurm/t409/sweep_score_job.sh noneigh_w0.5 $BASE/same_cell_average 0.5 >/dev/null
for K in 2 10; do
  L=$(sb sweep_reg_k$K --job-name=t409_sw_reg_k$K --time=01:00:00 --cpus-per-task=4 --mem=64000M \
    --array=0-42%12 --output=$S/logs/%x_%A_%a.out \
    $KIT/slurm/t409/late_job.sh ontology $S/late_k$K --chroms chr1 chr8 chr21 --n-nearest $K)
  # afterany: 2 of 43 targets fail by construction (DECISIONS.md 2026-12-10)
  sb sweep_score_k${K}_w0.5 --job-name=t409_sw_k${K} --time=02:00:00 --cpus-per-task=2 --mem=32000M \
    --dependency=afterany:$L --output=$S/logs/%x_%j.out \
    $KIT/slurm/t409/sweep_score_job.sh k${K}_w0.5 $S/late_k$K/pred/full 0.5 >/dev/null
done
tail -n 10 "$R/JOBS.tsv"
