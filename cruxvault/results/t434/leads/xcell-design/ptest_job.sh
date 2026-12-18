#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
# usage: sbatch --array=0-18 --time=00:20:00 -J t434_xcell-design_ptest ptest_job.sh <out dir>
set -euo pipefail
W=/scratch/mforooz/t434/leads/xcell-design
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
OUT=${1:?out}
echo "=== t434 xcell-design ptest job ${SLURM_JOB_ID:-local} task ${SLURM_ARRAY_TASK_ID:-0} host=$(hostname) $(date -u)"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_scorer"
source "$SLURM_TMPDIR/venv_scorer/bin/activate"
pip install -q --no-index h5py
cd "$KIT"
export PYTHONPATH="$KIT/src:$KIT"
python "$W/code/ptest.py" "$KIT" "$OUT" "${SLURM_ARRAY_TASK_ID:-0}"
echo "=== done $(date -u)"
