#!/bin/bash
# t434 next/proto_render job body (rendering-side prototypes; no training). Runs ON Fir;
# submitted only by slurm/t434/submit_proto_render.sh. Code: the pilot kit
# /scratch/mforooz/t434/next/single/kit (read-only here) plus $R/code (tools/t434/proto_render.py
# and tools/t434/shrink_train.py of this branch). Writes only under $R. Reads the final board's
# files and never changes them.
#   proto_render_job.sh refs                       the training reference table $R/refs.tsv
#   proto_render_job.sh score <out dir>            array task i = validation target i
#   proto_render_job.sh pc3                        array task i: tools/t434/proto_render.py pc3
#   proto_render_job.sh ridge3                     array task i: the ridge of target i fitted on
#                                                  chr1, chr8, chr21, models full and
#                                                  same_cell_average kept -> $R/ridge3
#   proto_render_job.sh traincore <seed> <libs>    array task i = library i of <libs>: the final
#                                                  model's core with the library hidden from the
#                                                  inputs (shrink_train.py core) -> $R/cores_train
#   proto_render_job.sh train <fold|expo> <libs> <per> <out dir>   array task i = libraries i*per ..
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
R=/scratch/mforooz/t434/proto/render
KIT=/scratch/mforooz/t434/next/single/kit
F=/scratch/mforooz/t434/final
R2=/scratch/mforooz/t434_rebuild_v2
TABLES=$R2/tables/eic_v1_7_acc34of34
AVERAGE=$R2/aux/eic_v1_7_acc34of34_average.h5
AVGCTL=$F/avg_control_v17.h5
TARGETS=$F/board/targets.tsv
RIDGE=$F/board/cores_late/_ridge/base_mm_nd_trainonly/val
TC=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/score_cache/validation
PEF=/scratch/mforooz/t406/pefold
LEAD=/scratch/mforooz/t434/leads/shrink-train
CHROMS=chr1,chr8,chr21
T=${SLURM_CPUS_PER_TASK:-1}
echo "=== t434 proto_render $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T OPENBLAS_NUM_THREADS=$T EIC_CLUSTER=fir
scorer_env() {     # as slurm/t434/single_job.sh score
  set +eu
  source /etc/profile >/dev/null 2>&1
  module load StdEnv/2023 python/3.11 scipy-stack || exit 3
  set -eu
  virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_scorer"
  source "$SLURM_TMPDIR/venv_scorer/bin/activate"
  pip install -q --no-index h5py
  cd "$KIT"
  export PYTHONPATH="$KIT/src:$KIT"
}
case "$MODE" in
  refs)
    scorer_env
    python "$R/code/proto_render.py" refs --pavg-root "$PEF/pavg" --oof "$PEF/truth/oof" --out "$R/refs.tsv" ;;
  score)
    OUT=${2:?out dir}
    scorer_env
    mkdir -p "$OUT"
    python "$R/code/proto_render.py" score --targets "$TARGETS" --task-id "$TASK" \
      --stores "$R/cores,$F/cores" --run final_mm_nd_trainonly --seeds 0,1,2 --tables "$TABLES" \
      --truth-cache "$TC" --avg-ctl "$AVGCTL" --ridge "$RIDGE" --ridge3 "$R/ridge3" --pc3 "$R/pc3" \
      --average "$AVERAGE" --pavg-root "$PEF/pavg" --refs "$R/refs.tsv" --chroms "$CHROMS" --out "$OUT" ;;
  modes)
    OUT=${2:?out dir}
    scorer_env
    mkdir -p "$OUT"
    python "$R/code/proto_render.py" modes --targets "$TARGETS" --task-id "$TASK" \
      --stores "$R/cores,$F/cores" --run final_mm_nd_trainonly --tables "$TABLES" \
      --truth-cache "$TC" --avg-ctl "$AVGCTL" --ridge "$RIDGE" --chroms "$CHROMS" --out "$OUT" ;;
  pc3)   # array task i: cross-cell mean plus 3 principal directions of target i -> $R/pc3
    scorer_env
    python "$R/code/proto_render.py" pc3 --targets "$TARGETS" --task-id "$TASK" --tables "$TABLES" \
      --average "$AVERAGE" --ridge "$RIDGE" --chroms "$CHROMS" --out "$R/pc3" ;;
  ridge3)
    scorer_env
    TRACK=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$TARGETS")
    [ -n "$TRACK" ] || { echo "task $TASK: no target"; exit 0; }
    if [ -s "$R/ridge3/rows/fit_$TRACK.tsv" ]; then echo "skip: $TRACK exists"; exit 0; fi
    python -m tools.t409.late predict --pool ontology --ontology "$KIT/cruxvault/results/t409/ontology.tsv" \
      --task 0 --assignment "$RIDGE/inputs/$TRACK/assignment.tsv" --index "$RIDGE/inputs/$TRACK/index.tsv" \
      --tables "$TABLES/measurements.tsv" --average "$AVERAGE" --out "$R/ridge3" --chroms chr1 chr8 chr21
    rm -f "$R/ridge3/pred/same_cell/counts/$TRACK.h5" ;;
  traincore)
    SEED=${2:?seed}; LIBS=${3:?libs}
    set +u; module load python/3.10.13; set -u            # as slurm/t434/single_job.sh core
    virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
    source "$SLURM_TMPDIR/venv_kit/bin/activate"
    pip install -q --no-index --upgrade pip
    pip install -q --no-index -r "$KIT/requirements-fir.txt"
    pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
    cd "$KIT"
    source "$KIT/slurm/_kit_pin.sh"
    export PYTHONNOUSERSITE=1 PYTHONPATH="$KIT/src:$KIT/tools:$KIT"
    ok=0
    for try in 1 2 3; do
      if python "$R/code/shrink_train.py" core --kit "$KIT" --run "$F/runs/final_mm_nd_trainonly/seed$SEED" \
           --tables "$TABLES" --inputs-tables "$TABLES" --libs "$LIBS" --task "$TASK" --per 1 \
           --chroms "$CHROMS" --out "$R/cores_train" --threads "$T"; then ok=1; break; fi
      echo "traincore try $try failed $(date -u)"
      [ "$try" = 3 ] || sleep 90
    done
    [ "$ok" = 1 ] || { echo "traincore failed 3 times" >&2; exit 1; } ;;
  train)
    KIND=${2:?fold|expo}; LIBS=${3:?libs}; PER=${4:-1}; OUT=${5:?out dir}
    scorer_env
    mkdir -p "$OUT"
    case "$KIND" in
      fold)   # the 47 training libraries that the fold model never used (lead shrink-train)
        python "$R/code/proto_render.py" train --libs "$LIBS" --task-id "$TASK" --per "$PER" \
          --sources "fold=$LEAD/cores/run_fold0/seed0/train" \
          --tables /project/def-maxwl/mforooz/ONION/tables/eic_v1_3 \
          --avg-ctl /scratch/mforooz/t406/F3/avg_control.h5 --truth-roots "$LEAD/truth_cache" \
          --ridge "$LEAD/share/ridge" --pavg-root "$PEF/pavg" --refs "$R/refs.tsv" \
          --chroms "$CHROMS" --out "$OUT" ;;
      expo)   # ATAC-seq and paired-end training libraries under the final models (fitted tracks)
        C=$R/cores_train/final_mm_nd_trainonly
        python "$R/code/proto_render.py" train --libs "$LIBS" --task-id "$TASK" --per "$PER" \
          --sources "seed0=$C/seed0/train,seed1=$C/seed1/train,seed2=$C/seed2/train" \
          --tables "$TABLES" --avg-ctl "$AVGCTL" --truth-roots "$PEF/truth/oof,$PEF/truth/pefold" \
          --pavg-root "$PEF/pavg" --refs "$R/refs.tsv" --chroms "$CHROMS" --out "$OUT" ;;
      *) echo "kind must be fold or expo" >&2; exit 2 ;;
    esac ;;
  *) echo "mode must be refs, score, modes, pc3, ridge3, traincore or train" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
