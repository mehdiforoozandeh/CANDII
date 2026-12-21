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
# a private copy: an edit of the script on /scratch while bash reads it broke 4 units in flight (2026-12-20)
cp $B/code/fastq_align.sbatch $SLURM_TMPDIR/align.sh
# two rounds: the second retries a unit whose ledger says failed (its downloads are kept, so it resumes)
for round in 1 2; do
  for i in $(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" ${PLAN:?}); do
    U=$(awk -F'\t' -v i=$((i+2)) 'NR==i{print $1}' ${UNITS:?})
    [ $round = 2 ] && [ "$(cut -f2 $B/meta/ledger.d/$U.tsv 2>/dev/null)" != failed ] && continue
    SLURM_ARRAY_TASK_ID=$i bash $SLURM_TMPDIR/align.sh || echo "unit row $i failed rc $?"
  done
done
