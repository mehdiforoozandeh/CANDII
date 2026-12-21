#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fastq_cnt
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --requeue
#SBATCH --output=/scratch/mforooz/epi4d_build/fastq/logs/cwk_%A_%a.out
# Count worker: array task t counts, one after another, the units on line t+1 of $PLAN by fastq_count.sbatch.
# A unit already counted (ledger "counted") is skipped; one not yet aligned is left "waiting".
#   PLAN=<file> UNITS=<tsv> KIT=<code dir> sbatch --array=0-<n-1> --time=<h> --export=ALL fastq_count_worker.sbatch
set -u
B=/scratch/mforooz/epi4d_build/fastq
for i in $(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" ${PLAN:?}); do
  U=$(awk -F'\t' -v i=$((i+2)) 'NR==i{print $1}' ${UNITS:?})
  [ "$(cut -f2 $B/meta/ledger.d/$U.cnt.tsv 2>/dev/null)" = counted ] && continue
  SLURM_ARRAY_TASK_ID=$i bash $B/code/fastq_count.sbatch || echo "unit row $i count failed rc $?"
done
