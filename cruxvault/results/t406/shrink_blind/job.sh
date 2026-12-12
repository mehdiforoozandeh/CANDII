#!/bin/bash
# t406 E3 job body (Nibi): shrink one fair blind track and score it on MOESM2 and MOESM4 (raw, no QN).
#   sbatch --array=0-50%12 job.sh <code dir> <plan tsv> <fair entry> <new entry> <scorer root>
# The scorer environment is slurm/t406/submit_fair_val.sh's scorer_env, verbatim.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
CODE=${1:?code}; PLAN=${2:?plan}; SRC=${3:?fair entry}; OUT=${4:?new entry}; SCORER=${5:?scorer}
TASK=${SLURM_ARRAY_TASK_ID:-0}
echo "=== t406 E3 shrink+score job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install -q --no-index h5py
export EIC_CLUSTER=nibi
cd "$CODE"
PYTHONPATH="$CODE" python -m tools.t406.shrink_blind run --plan "$PLAN" --task-id "$TASK" \
  --src "$SRC" --out "$OUT" --scorer "$SCORER"
echo "=== done $(date -u)"
