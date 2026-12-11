#!/bin/bash
# t406 E7 job body (expected p-value render; tools/t406/expectedp.py). Runs from the frozen code copy
# that runall.sh puts on the cluster; never submitted by hand.
#   job.sh val      <code> <chroms>     (Fir) array task i: tasks 0-42 sparse (with calibration), 43-56 PE fold
#   job.sh blind    <code> <cov> <pred> <tm entry> <avg> <out entry> <scorer>   (Nibi) array task i
#   job.sh progress <file> <pattern> <min lines>   sleeps 30 min; fails unless the file has the lines
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
NS=43
echo "=== t406 E7 $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
scorer_env() {         # iso/job.sh scorer_env, verbatim
  set +eu
  source /etc/profile >/dev/null 2>&1
  module load StdEnv/2023 python/3.11 scipy-stack || exit 3
  set -eu
  export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
  virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv"
  source "$SLURM_TMPDIR/venv/bin/activate"
  pip install -q --no-index h5py
  case $(hostname -f) in *fir*) export EIC_CLUSTER=fir ;; *) export EIC_CLUSTER=nibi ;; esac
}
row() {  # row <targets tsv> <index> -> T
  awk -F'\t' -v n=$(($2 + 2)) 'NR==n{print $1}' "$1"
}
case "$MODE" in
  val)
    CODE=${2:?code}; CH=${3:?chroms}; R=/scratch/mforooz/t406/expectedp
    if [ "$TASK" -lt "$NS" ]; then
      SET=sparse; T=$(row "$CODE/targets_sparse.tsv" "$TASK")
      E=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair; P=/scratch/mforooz/t406/FP/pred
      TC=$E/score_cache/validation
      CAL="--s1-cov /scratch/mforooz/t406/entry/val_t401_seed0_sparse/covariates.tsv --s1-pred /scratch/mforooz/t406/sparse/val_pred/t401_seed0_sparse"
    else
      SET=pefold; T=$(row "$CODE/targets_pefold.tsv" $((TASK - NS)))
      E=/scratch/mforooz/t406/entry/pefold_pf0_seed0; P=/scratch/mforooz/t406/pefold/PF2/pred
      TC=/scratch/mforooz/t406/pefold/truth/pefold; CAL=""
    fi
    [ -n "${T:-}" ] || { echo "no target row for task $TASK" >&2; exit 2; }
    scorer_env; cd "$CODE"
    PYTHONPATH="$CODE" python -m tools.t406.expectedp val --set "$SET" --track "$T" --entry "$E" \
      --pred "$P" --truth-cache "$TC" --chroms "$CH" --out "$R/val_$CH" $CAL ;;
  blind)
    CODE=${2:?}; COV=${3:?}; PRED=${4:?}; TME=${5:?}; AVG=${6:?}; OUT=${7:?}; SCORER=${8:?}
    scorer_env; cd "$CODE"
    PYTHONPATH="$CODE" python -m tools.t406.expectedp blind --cov "$COV" --pred "$PRED" --tm-entry "$TME" \
      --avg "$AVG" --out "$OUT" --scorer "$SCORER" --task-id "$TASK" ;;
  progress)
    F=${2:?file}; PAT=${3:?pattern}; MIN=${4:?min}
    sleep 1800
    n=$(cat $F 2>/dev/null | grep -c -- "$PAT" || true)
    echo "PROGRESS $F: ${n:-0} lines match '$PAT' (need $MIN) $(date -u)"
    [ "${n:-0}" -ge "$MIN" ] ;;
  *) echo "mode must be val, blind or progress" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
