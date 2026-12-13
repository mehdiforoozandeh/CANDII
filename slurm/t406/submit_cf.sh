#!/bin/bash
# t406 CF job body (Fir). Submitted by cruxvault/results/t406/covcf/runall.sh, never by hand:
#   sbatch [--array=0-42%12] submit_cf.sh predict <code dir> <kit dir> [cf_predict predict args]
#   sbatch [--array=0-42%12] submit_cf.sh metrics <code dir> <kit dir> [cf_predict metrics args]
# The array task id (0 without an array) is the row of the 43 scored validation targets of
# tracks_sparse.tsv (cf_predict.index_row). <code dir> holds a frozen copy of tools/t406.
#   predict: the kit's own venv and pin (as $KIT/slurm/minicandi/predict.sh), so the Predictor,
#            dataset and model code are the kit's, the code that made the S1 prediction (arm A)
#   metrics: the D4 conversion environment (python 3.11 scipy-stack + h5py) and the frozen scorer
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}; CODE=${2:?code dir}; KIT=${3:?kit dir}; shift 3
TASK=${SLURM_ARRAY_TASK_ID:-0}
echo "=== t406 CF $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
case "$MODE" in
  predict)
    set +u; module load python/3.10.13; set -u
    virtualenv -q --no-download "$SLURM_TMPDIR/venv"
    source "$SLURM_TMPDIR/venv/bin/activate"
    pip install -q --no-index --upgrade pip
    pip install -q --no-index -r "$KIT/requirements-fir.txt"
    pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
    cd "$KIT"
    source "$KIT/slurm/_kit_pin.sh"
    export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    python "$CODE/tools/t406/cf_predict.py" predict --kit "$KIT" --task-id "$TASK" "$@" ;;
  metrics)
    set +eu                  # /etc/profile and module are not nounset/errexit-clean
    source /etc/profile >/dev/null 2>&1
    module load StdEnv/2023 python/3.11 scipy-stack || exit 3
    set -eu
    export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv"
    source "$SLURM_TMPDIR/venv/bin/activate"
    pip install -q --no-index h5py
    cd "$CODE"
    python -m tools.t406.cf_predict metrics --task-id "$TASK" "$@" ;;
  *) echo "mode must be predict or metrics" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
