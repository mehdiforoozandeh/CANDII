#!/bin/bash
# t434 C27: the frozen recipe's steps on a kept ICC prediction store, ON Fir, from a frozen kit.
# Submitted only by slurm/t434/submit_icc_recipe.sh (budget gate, JOBS.tsv). The metric phase of a
# written store is slurm/onion_eval/score.sh, unchanged.
#
#   icc_recipe_job.sh ensemble <kit> <out store> <member store>...
#       The recipe's `ensemble: arithmetic` over the seed stores: onion_eval/ensemble_store.py
#       combine with NO dispersion factors (moment matching). Existing, tested code; this chunk
#       adds no copy of it.
#   icc_recipe_job.sh cap <kit> <member store> <recipe.json> <targets.tsv> <out store>
#       The recipe's `cap: ceiling` as a clip of mu (tools/t434/icc_recipe.py). Refuses a recipe
#       whose rho or late fusion cannot carry over to a count board -- see that module's docstring.
#
# Both steps hard-link every request they do not change, so a written store costs little space.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode ensemble|cap}
KIT=${2:?kit}
echo "=== t434 C27 icc_recipe $MODE job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
T0=$(date +%s)
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
T="${SLURM_CPUS_PER_TASK:-1}"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="$T" OPENBLAS_NUM_THREADS="$T" \
  MKL_NUM_THREADS="$T" FLEXIBLAS_NUM_THREADS="$T"
T1=$(date +%s)
case "$MODE" in
  ensemble)
    OUT=${3:?out store}; shift 3
    [ $# -ge 1 ] || { echo "ensemble needs at least one member store" >&2; exit 2; }
    for m in "$@"; do
      [ -s "$m/STORE.json" ] || { echo "member $m has no STORE.json" >&2; exit 2; }
    done
    python tools/onion_eval/ensemble_store.py combine --members "$@" --out "$OUT" ;;
  cap)
    MEMBER=${3:?member}; RECIPE=${4:?recipe}; TARGETS=${5:?targets}; OUT=${6:?out}
    python -m tools.t434.icc_recipe cap --member "$MEMBER" --recipe "$RECIPE" \
      --targets "$TARGETS" --out "$OUT" ;;
  *) echo "mode must be ensemble or cap" >&2; exit 2 ;;
esac
T2=$(date +%s)
echo "timing by phase (job): environment $((T1 - T0)) s, $MODE $((T2 - T1)) s, total $((T2 - T0)) s"
echo "=== done $(date -u)"
