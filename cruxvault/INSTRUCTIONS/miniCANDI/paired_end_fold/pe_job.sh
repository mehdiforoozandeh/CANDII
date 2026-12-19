#!/bin/bash
# t434 lead pe-fold (paired-end fold model). Runs ON Fir. Adapted from the zero-shot lead's
# zs_job.sh. Code: kit T434C30 (read-only repo code) for prediction, the ridge and scoring; kit
# T434C7 for the leak check (the training kit); $X/code (this folder's scripts; shrink_train.py and
# pe_score.py are byte-identical copies of the zero-shot lead's shrink_train.py and zs_score.py).
# Writes only under $X.
#   pe_job.sh core <libs.tsv> <per> <inputs tables dir> <store>   array task i = libraries i*per ..
#       the cores of the fold model (run_pe0, seed 0) with each library hidden
#   pe_job.sh ridge <per>                                         array task i = targets i*per ..
#       the neighbor-cell ridge of each left-out library (pe_ridge_prep.py sets what it may read)
#   pe_job.sh score <core dir> <out dir> <ridge dir|-> <rec|cap>  every finished core in the folder
#       (ONLY=<file of track ids> restricts it)
#   pe_job.sh verify                                              the leak check (pe_verify.py)
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
KIT_TRAIN=/project/def-maxwl/mforooz/onion_kit/T434C7
X=/scratch/mforooz/t434/leads/pe-fold
PE=$X/pe
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
SRCAVG=/scratch/mforooz/t434/aux/eic_v1_3_nd_average.h5
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
TRUTH=/project/6014832/mforooz/DATA_EIC_SYNAPSE
CHROMS=${CHROMS:-chr1,chr8,chr21}
T=${SLURM_CPUS_PER_TASK:-1}
echo "=== t434 pe-fold $* job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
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
kit_env() {        # as slurm/t434/core_job.sh kit_env; $1 = kit
  set +u; module load python/3.10.13; set -u
  virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
  source "$SLURM_TMPDIR/venv_kit/bin/activate"
  pip install -q --no-index --upgrade pip
  pip install -q --no-index -r "$1/requirements-fir.txt"
  pip install -q --no-index --find-links "$1/wheels" -r "$1/requirements-pypi.txt"
  cd "$1"
  source "$1/slurm/_kit_pin.sh"
  export PYTHONNOUSERSITE=1
}
case "$MODE" in
  core)
    LIBS=${2:?libs}; PER=${3:-1}; INTAB=${4:?inputs tables}; STORE=${5:?store}
    RUNDIR=${RUNDIR:-$PE/run_pe0/seed0}; RUNTABLES=${RUNTABLES:-$PE/tables_pe0}
    test -f "$RUNDIR/DONE" || { echo "the run $RUNDIR is not finished" >&2; exit 2; }
    kit_env "$KIT"
    export PYTHONPATH="$KIT/src:$KIT/tools:$KIT"
    python "$X/code/shrink_train.py" core --kit "$KIT" --run "$RUNDIR" --tables "$RUNTABLES" \
      --inputs-tables "$INTAB" --stats-tables "$TABLES" --libs "$LIBS" --task "$TASK" --per "$PER" \
      --chroms "$CHROMS" --out "$STORE" --threads "$T" ;;
  ridge)
    PER=${2:-1}
    scorer_env
    for i in $(seq $((TASK * PER)) $((TASK * PER + PER - 1))); do
      TR=$(awk -F'\t' -v i="$i" 'NR == i + 2 {print $1}' "$PE/lists/ridge_targets.tsv")
      [ -n "$TR" ] || continue
      python "$X/code/pe_ridge_prep.py" "$TABLES" "$SRCAVG" "$PE/lists/ridge_targets.tsv" "$i" "$X/ridge_prep"
      python -m tools.t434.fusion ridge --targets "$PE/lists/ridge_targets.tsv" --task-id "$i" \
        --tables "$X/ridge_prep/$TR/measurements.tsv" --average "$X/ridge_prep/$TR/members.h5" \
        --ontology "$KIT/cruxvault/results/t409/ontology.tsv" --chroms "$CHROMS" --out "$X/ridge"
    done
    ls "$X/ridge/rows" | tail -n 30 ;;
  score)
    CORES=${2:?core dir}; OUT=${3:?out}; RIDGE=${4:?ridge}; DEPTH=${5:?rec|cap}
    scorer_env
    mkdir -p "$OUT"
    ls "$CORES"/*.h5 | sort | while read -r f; do
      [ -f "$f.done" ] || { echo "not finished: $f" >&2; continue; }
      if [ -n "${ONLY:-}" ] && ! grep -q -w "$(basename "$f" .h5)" "$ONLY"; then continue; fi
      python "$X/code/pe_score.py" --kit "$KIT" --code "$X/code" --core "$f" --tables "$TABLES" \
        --avg-ctl "$AVGCTL" --ridge "$RIDGE" --truth official --truth-root "$TRUTH" \
        --cache "$X/truth_cache" --chroms "$CHROMS" --out "$OUT" --depth "$DEPTH"
    done
    ls "$OUT" | wc -l ;;
  oldprox)         # the two clean paired-end proxies of the EXISTING library fold, same scorer
    DEPTH=${2:?rec|cap}
    scorer_env
    OLDC=/scratch/mforooz/t434/leads/shrink-train/cores/run_fold0/seed0/train
    for pair in "C48M02 /scratch/mforooz/t434/leads/shrink-train/share/ridge" \
                "C31M20 /scratch/mforooz/t434/leads/xcell-blendfix/ridge_basend/train_pilot"; do
      set -- $pair
      python "$X/code/pe_score.py" --kit "$KIT" --code "$X/code" --core "$OLDC/$1.h5" --tables "$TABLES" \
        --avg-ctl "$AVGCTL" --ridge "$2" --truth official --truth-root "$TRUTH" \
        --cache "$X/truth_cache" --chroms "$CHROMS" --out "$X/scores/oldfold_$DEPTH" --depth "$DEPTH"
    done ;;
  verify)
    kit_env "$KIT_TRAIN"
    python "$X/code/pe_verify.py" "$KIT_TRAIN" "$PE/tables_pe0" "$PE/pe0.json" "$PE/lists/libs_pe0.tsv" "$PE/verify_pe0.json"
    sha256sum "$PE/tables_pe0/measurements.tsv" ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
