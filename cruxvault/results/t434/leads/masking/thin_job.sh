#!/bin/bash
# Input-thinning check, one array task per target (thin.py). Runs on Fir from the scratch folder.
#   thin_job.sh <kit> <run dir> <targets.tsv> <out> <n_windows> [<levels, e.g. all, or "" for every level> [train]]
#SBATCH --account=def-maxwl
#SBATCH --gres=none
exec 2>&1
set -euo pipefail
KIT=${1:?kit}; RUN=${2:?run}; TG=${3:?targets}; OUT=${4:?out}; NW=${5:?n_windows}
TASK=${SLURM_ARRAY_TASK_ID:-0}
HERE=/scratch/mforooz/t434/leads/masking
echo "=== thin job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
source "$SLURM_TMPDIR/venv_kit/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
O=/project/def-maxwl/mforooz/ONION
python "$HERE/thin.py" --kit "$KIT" --run "$RUN" --tables "$O/tables/eic_v1_3" \
  --evalset "$O/eval/eic_v1_3/evalset.json" --targets "$TG" --task-id "$TASK" --out "$OUT" \
  --n-windows "$NW" ${6:+--levels "$6"} ${7:+--from-train}
echo "=== done $(date -u)"
