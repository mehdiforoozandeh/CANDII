#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000M
# terms_job.sh <out dir> <arms json> <list: lines "val|fold<TAB>track"> [per]
set -euo pipefail
W=/scratch/mforooz/t434/leads/xcell-diagnosis
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
OUT=${1:?out}; ARMS=${2:?arms}; LIST=${3:?list}; PER=${4:-1}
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
awk -F'\t' -v a=$((SLURM_ARRAY_TASK_ID * PER)) -v n="$PER" 'NR > a && NR <= a + n' "$LIST" | while IFS=$'\t' read -r MODE TRACK; do
  [ -s "$OUT/${MODE}__${TRACK}.json" ] && continue
  python "$W/code/terms.py" "$KIT" "$MODE" "$TRACK" "$OUT" "$ARMS" || echo "FAILED $MODE $TRACK"
done
echo "=== done $(date -u)"
