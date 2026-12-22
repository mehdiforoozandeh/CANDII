#!/bin/bash
# t434 C14 ICC distribution arms (fork 13): one step of tools/t434/icc_dist.py, ON Fir, from the
# frozen kit T434C14. Submitted only by cruxvault/results/t434/arms/fork13/runall.sh (budget gate,
# JOBS.tsv). The metric phase of a written store is slurm/onion_eval/score.sh, unchanged.
#
#   icc_dist_job.sh fit   <kit> <run dir> <out dir>
#       -> <out dir>/fits.json (mixture and rho per assay, calibration regions)
#   icc_dist_job.sh write <kit> <run dir> <member store> <fits.json> <arm> <new store> [<diag.json>]
#       -> <new store> (FIT_REGIME items under <arm>, the rest hard-linked), ICC_DIST.json;
#          with <diag.json> also the calibrated mixture's own PIT deviation and 90% coverage
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode fit|write}
KIT=${2:?kit}
EV=/project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json
echo "=== t434 C14 icc_dist $MODE job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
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
  fit)
    RUN=${3:?run}; OUT=${4:?out}
    python -m tools.t434.icc_dist fit --run "$RUN" --evalset "$EV" --out "$OUT" ;;
  write)
    RUN=${3:?run}; MEMBER=${4:?member}; FITS=${5:?fits}; ARM=${6:?arm}; OUT=${7:?out}
    DIAG=${8:-}
    if [ -n "$DIAG" ]; then
      python -m tools.t434.icc_dist write --member "$MEMBER" --fits "$FITS" --arm "$ARM" \
        --out "$OUT" --diag "$DIAG" --run "$RUN" --evalset "$EV"
    else
      python -m tools.t434.icc_dist write --member "$MEMBER" --fits "$FITS" --arm "$ARM" --out "$OUT"
    fi ;;
  *) echo "mode must be fit or write" >&2; exit 2 ;;
esac
T2=$(date +%s)
echo "timing by phase (job): environment $((T1 - T0)) s, $MODE $((T2 - T1)) s, total $((T2 - T0)) s"
echo "=== done $(date -u)"
