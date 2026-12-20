#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fastq_aln
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --tmp=200G
#SBATCH --requeue
#SBATCH --output=/scratch/mforooz/epi4d_build/fastq/logs/wrk_%A_%a.out
# Worker of the FASTQ route: array task t aligns, one after another, the units on line t+1 of $PLAN (row indices of
# fastq_units.tsv, space separated), each by fastq_align.sbatch. One worker holds many units because the user's
# submit limit on Nibi is 1,000 queued jobs, shared with the other routes. A unit already aligned is skipped there.
#   PLAN=<file> UNITS=<tsv> sbatch --array=0-<n-1> --time=<h> --export=ALL fastq_worker.sbatch
set -u
B=/scratch/mforooz/epi4d_build/fastq
for i in $(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" ${PLAN:?}); do
  SLURM_ARRAY_TASK_ID=$i bash $B/code/fastq_align.sbatch || echo "unit row $i failed rc $?"
done
