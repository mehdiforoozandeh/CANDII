#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=t412_covstudy
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000M
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/mforooz/t412/covstudy/logs/%x_%j.out
# t412 covariate study on Fir (CPU). Stages are idempotent; a resubmit resumes.
# Usage: sbatch [--export=ALL,SHARD=i/n] tools/t412/covstudy_job.sh <stages...>
# Run order: (1) features mapproxy; (2) tracks pairs verify, as n shards; (3) aggregate.
set -euo pipefail
source /project/def-maxwl/mforooz/candi_venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python /scratch/mforooz/t412/covstudy/code/covstudy.py "$@" --shard "${SHARD:-0/1}" \
    --workers "${SLURM_CPUS_PER_TASK:-8}"
