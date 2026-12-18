#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000M
# usage: sbatch --array=0-8 --time=00:30:00 -J t434_xcell-design_shape shape_job.sh <out dir>
set -euo pipefail
W=/scratch/mforooz/t434/leads/xcell-design
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
OUT=${1:?out}
mapfile -t ALL < <(tail -n +2 /scratch/mforooz/t434/valboard/targets.tsv | cut -f1)
I=${SLURM_ARRAY_TASK_ID:-0}
TRACKS=("${ALL[@]:$((I * 5)):5}")
echo "=== t434 xcell-design shape job ${SLURM_JOB_ID:-local} task $I ${TRACKS[*]} host=$(hostname) $(date -u)"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_scorer"
source "$SLURM_TMPDIR/venv_scorer/bin/activate"
pip install -q --no-index h5py
cd "$KIT"
export PYTHONPATH="$KIT/src:$KIT"
python "$W/code/shape.py" "$KIT" "$OUT" "${TRACKS[@]}"
echo "=== done $(date -u)"
