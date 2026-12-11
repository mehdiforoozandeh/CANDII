#!/bin/bash
# t406 B1 job body: the input clamp diagnostic (tools/t406/clamp_diag.py target), one array task per
# sparse validation target (task id = row of the targets sorted by track, as the fair arrays).
# Used on Fir by cruxvault/results/t406/clamp/runall.sh; never submitted by hand.
#   sbatch [--array=0-42%12] submit_clamp.sh <code dir> <kit dir> [clamp_diag target args]
# Env: candi_venv (torch for minicandi.components.CountTransform); minicandi from the kit that
# made the fair prediction; tools/t406 from the frozen per-chunk code copy.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
CODE=${1:?code dir}; KIT=${2:?kit dir}; shift 2
TASK=${SLURM_ARRAY_TASK_ID:-0}
echo "=== t406 B1 clamp job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
set +u
source /project/6014832/mforooz/EpiDenoise/candi_venv/bin/activate
set -u
export PYTHONPATH="$KIT/src:$KIT/tools" PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
cd "$CODE"
python tools/t406/clamp_diag.py target --task-id "$TASK" "$@"
echo "=== done $(date -u)"
