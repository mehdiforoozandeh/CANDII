#!/bin/bash
# t406 E4 job body (isotonic height calibration). Runs ON Fir from the frozen code copy $R/code that
# runall.sh puts there; never submitted by hand.
#   job.sh sample   <code>   array task i: SUB_N fixed-seed scorer bins of the i-th sparse target's fair track
#   job.sh fit      <code>   the fold maps and the leave-one-cell-type-out maps (one job)
#   job.sh apply    <code>   array task i: fair, fair_shrink, fair_iso measures; tasks 0-42 sparse (LOCO
#                            maps), 43-56 PE fold (fold maps)
#   job.sh progress <file> <pattern> <min lines>   sleeps 30 min; fails unless the file has the lines
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
R=/scratch/mforooz/t406/iso
NS=43
echo "=== t406 E4 $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
scorer_env() {         # recipe job.sh scorer_env, verbatim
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
row() {  # row <targets tsv> <index> -> T A K CELL
  awk -F'\t' -v n=$(($2 + 2)) 'NR==n{print $1, $2, $3, $4}' "$1"
}
case "$MODE" in
  sample)
    CODE=${2:?code}
    read -r T A K CELL <<< "$(row "$CODE/targets_sparse.tsv" "$TASK")"
    [ -n "${T:-}" ] || { echo "no target row for task $TASK" >&2; exit 2; }
    E=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair
    OUT=$R/sub/$T.npz
    [ -s "$OUT" ] && { echo "skip: $OUT exists"; exit 0; }
    scorer_env; cd "$CODE"
    python -m tools.t406.iso sample --track "$T" --fair-raw "$E/raw/$T/$T.npy" \
      --truth-cache "$E/score_cache/validation" --out "$OUT" ;;
  fit)
    CODE=${2:?code}
    scorer_env; cd "$CODE"
    python -m tools.t406.iso fit --sub-dir "$R/sub" --targets-sparse "$CODE/targets_sparse.tsv" \
      --targets-pefold "$CODE/targets_pefold.tsv" --out-dir "$R/maps" ;;
  apply)
    CODE=${2:?code}
    if [ "$TASK" -lt "$NS" ]; then
      SET=sparse; read -r T A K CELL <<< "$(row "$CODE/targets_sparse.tsv" "$TASK")"
      E=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair; TC=$E/score_cache/validation
    else
      SET=pefold; read -r T A K CELL <<< "$(row "$CODE/targets_pefold.tsv" $((TASK - NS)))"
      E=/scratch/mforooz/t406/entry/pefold_pf0_seed0; TC=/scratch/mforooz/t406/pefold/truth/pefold
    fi
    [ -n "${T:-}" ] || { echo "no target row for task $TASK" >&2; exit 2; }
    OUT=$R/apply/${SET}_$T.tsv
    [ -s "$OUT" ] && { echo "skip: $OUT exists"; exit 0; }
    mkdir -p "$R/apply"
    scorer_env; cd "$CODE"
    python -m tools.t406.iso apply --set "$SET" --track "$T" --assay "$A" --assay-class "$K" \
      --cell "$CELL" --fair-raw "$E/raw/$T/$T.npy" --truth-cache "$TC" --maps-dir "$R/maps" \
      --grid-sparse "$CODE/grid_sparse.tsv" --fold-tracks "$CODE/targets_pefold.tsv" \
      --targets-sparse "$CODE/targets_sparse.tsv" --out "$OUT" ;;
  progress)
    F=${2:?file}; PAT=${3:?pattern}; MIN=${4:?min}
    sleep 1800
    n=$(cat $F 2>/dev/null | grep -c -- "$PAT" || true)
    echo "PROGRESS $F: ${n:-0} lines match '$PAT' (need $MIN) $(date -u)"
    [ "${n:-0}" -ge "$MIN" ] ;;
  *) echo "mode must be sample, fit, apply or progress" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
