#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=2
#SBATCH --mem=8000M
set -euo pipefail
W=/scratch/mforooz/t434/leads/xcell-diagnosis
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
OUT=${1:?out}; CHS=${2:-all}
TRACK=$(awk -F'\t' -v i="${SLURM_ARRAY_TASK_ID:-0}" 'NR == i + 2 {print $1}' /scratch/mforooz/t434/valboard/targets.tsv)
echo "=== t434 xcell-diagnosis job ${SLURM_JOB_ID:-local} task ${SLURM_ARRAY_TASK_ID:-0} $TRACK host=$(hostname) $(date -u)"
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
python "$W/code/decomp.py" "$KIT" "$TRACK" "$OUT" "$CHS"
echo "=== done $(date -u)"
