#!/bin/bash
# t434 dna-encoder investigation: run one command line in the code tree (exploration only).
#   sbatch [-p cs-gpu-research --gres=gpu:1] -J dn_<name> -o $E/logs/%x-%j.out dna_job.sh '<commands>'
# $PY is the t412 python; the commands run with bash -c in $E/code with PYTHONPATH set.
#SBATCH -A compbio-lab
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=0-04:00
#SBATCH --requeue
set -uo pipefail
export E=/project/compbio-lab/mfa76/explore/dna
export PY=/project/compbio-lab/mfa76/envs/t412/bin/python
cd $E/code; export PYTHONPATH=$E/code/src:$E/code/tools:$E/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local}: $1"; nvidia-smi -L 2>/dev/null || true
T0=$(date +%s); bash -c "$1"; rc=$?
echo "=== done $(date) rc $rc wall_seconds $(($(date +%s) - T0))"; exit $rc
