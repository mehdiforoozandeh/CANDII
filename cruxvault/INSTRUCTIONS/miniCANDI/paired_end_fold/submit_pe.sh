#!/bin/bash
# t434 lead pe-fold: submit the whole chain ON Fir (run once, from any folder). Prints
# "<job name> <job id>" lines. The reservation of every job is in JOBS.tsv before this runs.
set -euo pipefail
X=/scratch/mforooz/t434/leads/pe-fold
PE=$X/pe
KT=/project/def-maxwl/mforooz/onion_kit/T434C7
TAB=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EXC=fc30606,fc30625,fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXC --kill-on-invalid-dep=yes"
cd "$X"
export ONION_RETRY_OF=none          # the training script never resubmits itself (no job outside the ledger)
sub() { local n=$1; shift; local id; id=$($SB --job-name="$n" "$@" | cut -d';' -f1); echo "$n $id" >&2; echo "$id"; }
AVG=$(sub t434_pe-fold_pe0_average --cpus-per-task=4 --mem=16000M --time=0:30:00 --output=logs/%x_%j.out \
  "$KT/slurm/t406/final_job.sh" avgtool "$KT" "$KT" \
  "build --tables $PE/tables_pe0 --config $PE/pe0.json --out $PE/average_pe0.h5" \
  "check --tables $PE/tables_pe0 --config $PE/pe0.json --mode train --average $PE/average_pe0.h5 --out $PE/rolecheck_pe0.tsv")
sub t434_pe-fold_pe0_verify --dependency=afterok:$AVG --cpus-per-task=1 --mem=4000M --time=0:15:00 \
  --output=logs/%x_%j.out code/pe_job.sh verify >/dev/null
mkdir -p "$PE/run_pe0/seed0"
TR=$(sub t434_pe-fold_pe0_train_s0 --dependency=afterok:$AVG --cpus-per-task=12 --mem=48000M --time=7:00:00 \
  --output="$PE/run_pe0/seed0/train_%j.out" "$KT/slurm/minicandi/train.sh" "$KT" "$PE/pe0.json" "$PE/tables_pe0" 0 "$PE/run_pe0/seed0" cpu)
sub t434_pe-fold_ridge --array=0-1 --cpus-per-task=7 --mem=28000M --time=0:45:00 \
  --output=logs/%x_%A_%a.out code/pe_job.sh ridge 6 >/dev/null
CO=$(sub t434_pe-fold_core --dependency=afterok:$TR --array=0-5 --cpus-per-task=2 --mem=8000M --time=1:30:00 \
  --output=logs/%x_%A_%a.out code/pe_job.sh core "$PE/lists/libs_pe0_scored.tsv" 2 "$TAB" "$X/cores")
S1=$(sub t434_pe-fold_score_rec --dependency=afterany:$CO --cpus-per-task=3 --mem=12000M --time=0:40:00 \
  --output=logs/%x_%j.out code/pe_job.sh score "$X/cores/run_pe0/seed0/train" "$X/scores/pe_rec" "$X/ridge" rec)
sub t434_pe-fold_score_cap --dependency=afterany:$S1 --cpus-per-task=3 --mem=12000M --time=0:40:00 \
  --output=logs/%x_%j.out code/pe_job.sh score "$X/cores/run_pe0/seed0/train" "$X/scores/pe_cap" "$X/ridge" cap >/dev/null
O1=$(sub t434_pe-fold_oldprox_rec --cpus-per-task=3 --mem=12000M --time=0:15:00 \
  --output=logs/%x_%j.out code/pe_job.sh oldprox rec)
sub t434_pe-fold_oldprox_cap --dependency=afterany:$O1 --cpus-per-task=3 --mem=12000M --time=0:15:00 \
  --output=logs/%x_%j.out code/pe_job.sh oldprox cap >/dev/null
