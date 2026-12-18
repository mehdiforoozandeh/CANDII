#!/bin/bash
# Headroom lead, nearest-training-cell-type test: array task i runs nearest.py on group i.
#   sbatch --job-name=t434_headroom_nearest --array=0-2 --output=logs/%x_%A_%a.out nearest_job.sh
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=0:40:00
set -euo pipefail
B=/scratch/mforooz/t434/leads/headroom
GROUPS_=("M22,M26,M21" "M16,M18,M32" "M20,M17,M29")
LIST=${GROUPS_[${SLURM_ARRAY_TASK_ID:-0}]}
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install -q --no-index h5py
cd "$B/code"
export PYTHONPATH="$B/code/src:$B/code"
echo "=== nearest job ${SLURM_JOB_ID:-local} task ${SLURM_ARRAY_TASK_ID:-0} list $LIST $(hostname) $(date -u)"
python "$B/code/nearest.py" "$LIST" "$B/nearest"
echo "=== done $(date -u)"
