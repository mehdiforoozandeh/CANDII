#!/bin/bash
# t409 late fusion: is the neighbour gain real? Pilot chromosomes only (PI 2026-12-11).
#   (1) held-out pilot chromosome: per-chromosome scores of the control and of every k = 5 blend
#       weight (0 to 0.75) and the no-neighbour blend, so the weight can be picked on two of
#       chr1/8/21 and read on the third (no new predictions);
#   (2) random-neighbour control: the regression with the nearest-cell lists in random order
#       (late.py --pool random, k = 5), blended at 0.625 and 0.5: same feature count, no similarity;
#   (3) the no-neighbour and empirical-pool blends at 0.625, to pair with the chosen weight.
#   bash $KIT/slurm/t409/submit_late_check.sh
# Appends to JOBS.tsv; refuses to run twice.
set -euo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
S=$R/sweep
EXCL=fc10713,fc10715,fc30238,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc20603,fc30522,fc20632
grep -q '^check_' "$R/JOBS.tsv" && { echo "check already submitted; never resubmit" >&2; exit 2; }
mkdir -p "$R/check/logs"
cd "$R"
sb() { local name=$1; shift; local id
       id=$(sbatch --account=def-maxwl --parsable --gres=none --export=ALL --exclude=$EXCL "$@"); id=${id%%;*}
       printf '%s\t%s\n' "$name" "$id" >> "$R/JOBS.tsv"; echo "$id"; }
pc() { sb check_perchrom_$1 --job-name=t409_pc_$1 --time=03:00:00 --cpus-per-task=2 --mem=32000M \
         --output=$R/check/logs/%x_%j.out $KIT/slurm/t409/perchrom_score_job.sh "$1" "$2" >/dev/null; }
pc control $R/pred/control/sparse
pc k5_w0.5 $R/pred/late_ontology/sparse
for W in 0 0.25 0.375 0.625 0.75; do pc k5_w$W $S/pred/k5_w$W; done
pc noneigh_w0.5 $S/pred/noneigh_w0.5
blend() { sb check_score_$1 --job-name=t409_ck_$1 --time=02:00:00 --cpus-per-task=2 --mem=32000M \
            --output=$R/check/logs/%x_%j.out "${@:4}" $KIT/slurm/t409/sweep_score_job.sh "$1" "$2" "$3" >/dev/null; }
blend noneigh_w0.625 $R/late/ontology/pred/same_cell_average 0.625
blend emp_w0.625 $R/late/empirical/pred/full 0.625
L=$(sb check_reg_random --job-name=t409_ck_reg_random --time=01:00:00 --cpus-per-task=4 --mem=64000M \
  --array=0-42%12 --output=$R/check/logs/%x_%A_%a.out \
  $KIT/slurm/t409/late_job.sh random $S/late_random --chroms chr1 chr8 chr21)
# afterany: 2 of 43 targets fail by construction (DECISIONS.md 2026-12-10)
blend random_w0.625 $S/late_random/pred/full 0.625 --dependency=afterany:$L
blend random_w0.5 $S/late_random/pred/full 0.5 --dependency=afterany:$L
tail -n 14 "$R/JOBS.tsv"
