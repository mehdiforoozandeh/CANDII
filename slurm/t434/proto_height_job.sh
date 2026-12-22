#!/bin/bash
# t434 next/proto_height job body (height faults of the final models). Runs ON Fir; submitted only
# by slurm/t434/submit_proto_height.sh. Reads the pilot kit $BASEKIT and the final board's files
# and never changes them. Writes only under $R = /scratch/mforooz/t434/proto/height.
#   proto_height_job.sh libs                        $R/libs.tsv (widened hidden-library list)
#   proto_height_job.sh tablestat                   $R/tablestat.tsv
#   proto_height_job.sh traincore <seed> <libs>     array task i = library i: the final model's
#                                                   core with the library hidden -> $R/cores_train
#   proto_height_job.sh corestat <tracks> <per> <sources> <out dir>   array task i
#   proto_height_job.sh core <kit> <run dir> <targets> <store>        array task i (val cores)
#   proto_height_job.sh traincore_run <kit> <run dir> <libs> <store>  array task i (hidden library)
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
R=/scratch/mforooz/t434/proto/height
BASEKIT=/scratch/mforooz/t434/next/single/kit
F=/scratch/mforooz/t434/final
R2=/scratch/mforooz/t434_rebuild_v2
TABLES=$R2/tables/eic_v1_7_acc34of34
EV=$R2/eval/eic_v1_7_acc34of34/evalset.json
AVGCTL=$F/avg_control_v17.h5
MM=$F/runs/mm_tracks_eic_v1_7_acc34of34_nd.tsv
TC=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/score_cache/validation
PEF=/scratch/mforooz/t406/pefold
CHROMS=chr1,chr8,chr21
T=${SLURM_CPUS_PER_TASK:-1}
echo "=== t434 proto_height $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T OPENBLAS_NUM_THREADS=$T EIC_CLUSTER=fir
scorer_env() {     # as slurm/t434/single_job.sh score
  set +eu
  source /etc/profile >/dev/null 2>&1
  module load StdEnv/2023 python/3.11 scipy-stack || exit 3
  set -eu
  virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_scorer"
  source "$SLURM_TMPDIR/venv_scorer/bin/activate"
  pip install -q --no-index h5py
  cd "$BASEKIT"
  export PYTHONPATH="$BASEKIT/src:$BASEKIT"
}
torch_env() {      # as slurm/t434/single_job.sh core; $1 = kit
  set +u; module load python/3.10.13; set -u
  virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
  source "$SLURM_TMPDIR/venv_kit/bin/activate"
  pip install -q --no-index --upgrade pip
  pip install -q --no-index -r "$1/requirements-fir.txt"
  pip install -q --no-index --find-links "$1/wheels" -r "$1/requirements-pypi.txt"
  cd "$1"
  KIT="$1"                           # _kit_pin.sh reads $KIT
  source "$1/slurm/_kit_pin.sh"
  export PYTHONNOUSERSITE=1
}
traincore() {      # kit, run dir, libs, store
  ok=0
  for try in 1 2 3; do
    if PYTHONPATH="$1/src:$1/tools:$1" python "$R/code/shrink_train.py" core --kit "$1" --run "$2" \
         --tables "$TABLES" --inputs-tables "$TABLES" --libs "$3" --task "$TASK" --per 1 \
         --chroms "$CHROMS" --out "$4" --threads "$T"; then ok=1; break; fi
    echo "traincore try $try failed $(date -u)"
    [ "$try" = 3 ] || sleep 90
  done
  [ "$ok" = 1 ] || { echo "traincore failed 3 times" >&2; exit 1; }
}
case "$MODE" in
  libs)
    scorer_env
    python "$R/code/proto_height.py" libs --tables "$TABLES" \
      --done "/scratch/mforooz/t434/proto/render/cores_train/final_mm_nd_trainonly/seed0/train" \
      --out "$R/libs.tsv" ;;
  tablestat)
    scorer_env
    python "$R/code/proto_height.py" tablestat --tables "$TABLES" --mm-table "$MM" \
      --out "$R/tablestat.tsv" --procs "$T" ;;
  traincore)
    SEED=${2:?seed}; LIBS=${3:?libs}
    torch_env "$BASEKIT"
    traincore "$BASEKIT" "$F/runs/final_mm_nd_trainonly/seed$SEED" "$LIBS" "$R/cores_train" ;;
  traincore_run)
    KIT=${2:?kit}; RUN=${3:?run dir}; LIBS=${4:?libs}; STORE=${5:?store}
    [ -s "$RUN/ckpt.pt" ] || { echo "$RUN: no ckpt.pt" >&2; exit 2; }
    torch_env "$KIT"
    traincore "$KIT" "$RUN" "$LIBS" "$STORE" ;;
  core)
    KIT=${2:?kit}; RUN=${3:?run dir}; TG=${4:?targets}; STORE=${5:?store}
    [ -s "$RUN/ckpt.pt" ] || { echo "$RUN: no ckpt.pt" >&2; exit 2; }
    torch_env "$KIT"
    ok=0
    for try in 1 2 3; do
      if python -m tools.t434.core predict --kit "$KIT" --run "$RUN" --tables "$TABLES" \
           --evalset "$EV" --split val --targets "$TG" --task-id "$TASK" --chroms "$CHROMS" \
           --out "$STORE"; then ok=1; break; fi
      echo "core predict try $try failed $(date -u)"
      [ "$try" = 3 ] || sleep 90
    done
    [ "$ok" = 1 ] || { echo "core predict failed 3 times" >&2; exit 1; } ;;
  sweep)           # sweep <seed> <libs> <tag> <dlog2> <flip>: array task i = libraries 4i .. 4i+3, chr21 only
    SEED=${2:?seed}; LIBS=${3:?libs}; TAG=${4:?tag}; DL=${5:?dlog2}; FLIP=${6:?flip}
    torch_env "$BASEKIT"
    PYTHONPATH="$BASEKIT/src:$BASEKIT/tools:$BASEKIT" python "$R/code/proto_height_sweep.py" \
      --dlog2 "$DL" --flip-run-type "$FLIP" -- --kit "$BASEKIT" \
      --run "$F/runs/final_mm_nd_trainonly/seed$SEED" --tables "$TABLES" --inputs-tables "$TABLES" \
      --libs "$LIBS" --task "$TASK" --per 4 --chroms chr21 --out "$R/cores_sweep/$TAG" --threads "$T" ;;
  sweepown)        # sweepown <seed> <libs> <tag> <cols>: as sweep; the named covariates are the library's own
    SEED=${2:?seed}; LIBS=${3:?libs}; TAG=${4:?tag}; COLS=${5:?cols}
    torch_env "$BASEKIT"
    PYTHONPATH="$BASEKIT/src:$BASEKIT/tools:$BASEKIT" python "$R/code/proto_height_sweep.py" \
      --own-cols "$COLS" -- --kit "$BASEKIT" \
      --run "$F/runs/final_mm_nd_trainonly/seed$SEED" --tables "$TABLES" --inputs-tables "$TABLES" \
      --libs "$LIBS" --task "$TASK" --per 4 --chroms chr21 --out "$R/cores_sweep/$TAG" --threads "$T" ;;
  valown)          # valown <seed> <targets> <tag> <cols>: validation cores at a request with own covariates
    SEED=${2:?seed}; TG=${3:?targets}; TAG=${4:?tag}; COLS=${5:?cols}
    torch_env "$BASEKIT"
    PYTHONPATH="$BASEKIT/src:$BASEKIT/tools:$BASEKIT" python "$R/code/proto_height_sweep.py" \
      --own-cols "$COLS" --entry core -- --kit "$BASEKIT" \
      --run "$F/runs/final_mm_nd_trainonly/seed$SEED" --tables "$TABLES" --evalset "$EV" --split val \
      --targets "$TG" --task-id "$TASK" --chroms "$CHROMS" --out "$R/cores_valsweep/$TAG" ;;
  ckptstat)
    RUNS=${2:?runs a,b,c}; OUT=${3:?out tsv}
    torch_env "$BASEKIT"
    python "$R/code/proto_height.py" ckptstat --kit "$BASEKIT" --runs "$RUNS" --out "$OUT" ;;
  corestat)
    TRACKS=${2:?tracks}; PER=${3:?per}; SRC=${4:?sources}; OUT=${5:?out dir}; CHROMS=${6:-$CHROMS}
    scorer_env
    mkdir -p "$OUT"
    python "$R/code/proto_height.py" corestat --tracks "$TRACKS" --task-id "$TASK" --per "$PER" \
      --sources "$SRC" --tables "$TABLES" --truth-roots "$TC,$PEF/truth/oof,$PEF/truth/pefold" \
      --avg-ctl "$AVGCTL" --chroms "$CHROMS" --out "$OUT" ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
