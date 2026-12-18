#!/bin/bash
# Headroom lead: one Slurm task runs headroom.py on a comma list of target indices.
#   sbatch ... job.sh <out dir>   with TASKLISTS="0,1|2,3|..." exported; task i takes list i.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
OUT=${1:?out dir}
B=/scratch/mforooz/t434/leads/headroom
IFS='|' read -r -a L <<< "$TASKLISTS"
LIST=${L[${SLURM_ARRAY_TASK_ID:-0}]}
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
echo "=== headroom job ${SLURM_JOB_ID:-local} task ${SLURM_ARRAY_TASK_ID:-0} list $LIST $(hostname) $(date -u)"
python "$B/code/headroom.py" "$LIST" "$OUT"
echo "=== done $(date -u)"
