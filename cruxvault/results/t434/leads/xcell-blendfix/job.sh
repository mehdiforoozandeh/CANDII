#!/bin/bash
# t434 lead xcell-blendfix. Runs ON Fir. Code: frozen kit T434C30 (read-only) plus $X/code/blendfix.py.
#   job.sh "<line>;<line>;..."   each line: "<mode> <set> <variant|-> <tag> <chroms> <task ids,comma>"
#   array task i runs line i (0-based).
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
X=/scratch/mforooz/t434/leads/xcell-blendfix
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
PLAN=${1:?plan file}
LINE=$(sed -n "$(( ${SLURM_ARRAY_TASK_ID:-0} + 1 ))p" "$PLAN")
echo "=== $SLURM_JOB_NAME job ${SLURM_JOB_ID:-local} task ${SLURM_ARRAY_TASK_ID:-0} host=$(hostname) $(date -u) :: $LINE"
set +eu; source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack || exit 3; set -eu
T=${SLURM_CPUS_PER_TASK:-1}
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T OPENBLAS_NUM_THREADS=$T EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/v"; source "$SLURM_TMPDIR/v/bin/activate"
pip install -q --no-index h5py
cd "$KIT"; export PYTHONPATH="$KIT/src:$KIT"
echo "$LINE" | tr ';' '\n' | while read -r MODE SET VAR TAG CHROMS IDS; do
  [ -n "$MODE" ] || continue
  for i in ${IDS//,/ }; do
    python "$X/code/blendfix.py" "$MODE" --set "$SET" --variant "${VAR/-/base}" --tag "$TAG" --chroms "$CHROMS" --task "$i" --out "$X" --forms "${FORMS:-}" ${EXTRA:-}
  done
done
echo "=== done $(date -u)"
