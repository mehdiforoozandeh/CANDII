#!/bin/bash
# t434 cross-cell-type programme, zero-shot baseline. Runs ON Fir. Code: kit T434C30 (read-only
# repo code), $X/code (this folder's scripts, and tools/t434/shrink_train.py of branch
# exp/t434-lead-shrink-train, copied unchanged). Writes only under $X.
#   zs_job.sh core <libs.tsv> <per> <inputs tables dir> <store>   array task i = libraries i*per ..
#       the cores of the zero-shot model (run_zs0, seed 0) with each library hidden
#       With RUNDIR and RUNTABLES set, the cores of that run instead (the full model, seed 0, on
#       the libraries that have no stored core of it).
#   zs_job.sh ridge <per>                                         array task i = targets i*per ..
#       the neighbor-cell ridge of each left-out library (zs_ridge_prep.py sets what it may read)
#   zs_job.sh score <core dir> <out dir> <official|counts> <ridge dir|-> <per>   array task i = files i*per ..
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
X=/scratch/mforooz/t434/leads/xcell-zeroshot
ZS=$X/zs
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
SRCAVG=/scratch/mforooz/t434/aux/eic_v1_3_nd_average.h5
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
TRUTH=/project/6014832/mforooz/DATA_EIC_SYNAPSE
CELLS=C31,C46,C12,C24
CHROMS=${CHROMS:-chr8,chr21}
T=${SLURM_CPUS_PER_TASK:-1}
echo "=== t434 xcell-zeroshot $* job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T OPENBLAS_NUM_THREADS=$T EIC_CLUSTER=fir
scorer_env() {     # as slurm/t434/shrink_train_job.sh
  set +eu
  source /etc/profile >/dev/null 2>&1
  module load StdEnv/2023 python/3.11 scipy-stack || exit 3
  set -eu
  virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_x"
  source "$SLURM_TMPDIR/venv_x/bin/activate"
  pip install -q --no-index h5py
  cd "$KIT"
  export PYTHONPATH="$KIT/src:$KIT"
}
case "$MODE" in
  core)
    LIBS=${2:?libs}; PER=${3:-1}; INTAB=${4:?inputs tables}; STORE=${5:?store}
    RUNDIR=${RUNDIR:-$ZS/run_zs0/seed0}; RUNTABLES=${RUNTABLES:-$ZS/tables_zs0}
    test -f "$RUNDIR/DONE" || { echo "the run $RUNDIR is not finished" >&2; exit 2; }
    set +u; module load python/3.10.13; set -u            # as slurm/t434/core_job.sh kit_env
    virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
    source "$SLURM_TMPDIR/venv_kit/bin/activate"
    pip install -q --no-index --upgrade pip
    pip install -q --no-index -r "$KIT/requirements-fir.txt"
    pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
    cd "$KIT"
    source "$KIT/slurm/_kit_pin.sh"
    export PYTHONNOUSERSITE=1 PYTHONPATH="$KIT/src:$KIT/tools:$KIT"
    python "$X/code/shrink_train.py" core --kit "$KIT" --run "$RUNDIR" --tables "$RUNTABLES" \
      --inputs-tables "$INTAB" --stats-tables "$TABLES" --libs "$LIBS" --task "$TASK" --per "$PER" \
      --chroms "$CHROMS" --out "$STORE" --threads "$T" ;;
  ridge)
    PER=${2:-1}
    scorer_env
    for i in $(seq $((TASK * PER)) $((TASK * PER + PER - 1))); do
      TR=$(awk -F'\t' -v i="$i" 'NR == i + 2 {print $1}' "$X/lists/ridge_targets.tsv")
      [ -n "$TR" ] || continue
      python "$X/code/zs_ridge_prep.py" "$TABLES" "$SRCAVG" "$X/lists/ridge_targets.tsv" "$i" "$X/ridge_prep" "$CELLS"
      python -m tools.t434.fusion ridge --targets "$X/lists/ridge_targets.tsv" --task-id "$i" \
        --tables "$X/ridge_prep/$TR/measurements.tsv" --average "$X/ridge_prep/$TR/members.h5" \
        --ontology "$KIT/cruxvault/results/t409/ontology.tsv" --chroms "$CHROMS" --out "$X/ridge"
    done
    ls "$X/ridge/rows" | tail -n 12 ;;
  score)
    CORES=${2:?core dir}; OUT=${3:?out}; TRUTHMODE=${4:?truth}; RIDGE=${5:?ridge}; PER=${6:-1}
    scorer_env
    mkdir -p "$OUT"
    ls "$CORES"/*.h5 | sort | awk -v a=$((TASK * PER)) -v n="$PER" 'NR > a && NR <= a + n' | while read -r f; do
      [ -f "$f.done" ] || { echo "not finished: $f" >&2; continue; }
      if [ -n "${ONLY:-}" ] && ! grep -q -w "$(basename "$f" .h5)" "$ONLY"; then continue; fi
      python "$X/code/zs_score.py" --kit "$KIT" --code "$X/code" --core "$f" --tables "$TABLES" \
        --avg-ctl "$AVGCTL" --ridge "$RIDGE" --truth "$TRUTHMODE" --truth-root "$TRUTH" \
        --cache "$X/truth_cache" --chroms "$CHROMS" --out "$OUT" --depth "${DEPTH:-rec}"
    done ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
