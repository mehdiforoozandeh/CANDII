#!/bin/bash
# t434 lead shrink-train: the shrinkage factor fitted on training libraries. Runs ON Fir;
# submitted only by slurm/t434/submit_shrink_train.sh. Code: kit T434C30 (read-only repo code)
# plus $X/code (tools/t434/shrink_train.py and tools/t434/xcell_attn.py of this branch).
# Writes only under $X.
#   shrink_train_job.sh core <trainonly|fold> <libs.tsv> <per>     array task i = libraries i*per ..
#   shrink_train_job.sh grid <store dir of cores> <out dir> <per> <split>   array task i = files i*per ..
#   shrink_train_job.sh score <tag> "<weights>" "<fits names>"     array task i = validation target i
#       each weight is blended once (tools.t434.fusion blend), then rendered with each
#       $X/fits/<name>.json (tools.t434.recipe materialize, no ceiling, as the model-share sweep)
#       and scored on the pilot chromosomes with the frozen scorer's measures
#       -> $X/<tag>/scores/<name>_w<weight>/<track>.tsv
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
X=/scratch/mforooz/t434/leads/shrink-train
W=/scratch/mforooz/t434/valboard
CAL=/scratch/mforooz/t434/leads/calibration/fold
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
TRUTH=/project/6014832/mforooz/DATA_EIC_SYNAPSE
RIDGE=$W/cores_late/_ridge/base_mm_nd_trainonly/val
CHROMS=chr1,chr8,chr21
R=cruxvault/results/t434
T=${SLURM_CPUS_PER_TASK:-1}
echo "=== t434 shrink-train $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T OPENBLAS_NUM_THREADS=$T EIC_CLUSTER=fir
scorer_env() {     # as slurm/t434/xcell_attn_job.sh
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
    KIND=${2:?kind}; LIBS=${3:?libs}; PER=${4:-1}
    set +u; module load python/3.10.13; set -u            # as slurm/t434/core_job.sh kit_env
    virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
    source "$SLURM_TMPDIR/venv_kit/bin/activate"
    pip install -q --no-index --upgrade pip
    pip install -q --no-index -r "$KIT/requirements-fir.txt"
    pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
    cd "$KIT"
    source "$KIT/slurm/_kit_pin.sh"
    export PYTHONNOUSERSITE=1 PYTHONPATH="$KIT/src:$KIT/tools:$KIT"
    case "$KIND" in
      trainonly) RUN=/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed0; TB=$TABLES ;;
      fold) RUN=$CAL/run_fold0/seed0; TB=$CAL/tables_fold0 ;;
      *) echo "kind $KIND?" >&2; exit 2 ;;
    esac
    python "$X/code/shrink_train.py" core --kit "$KIT" --run "$RUN" --tables "$TB" \
      --inputs-tables "$CAL/tables_fold0" --libs "$LIBS" --task "$TASK" --per "$PER" \
      --chroms "$CHROMS" --out "$X/cores" --threads "$T" ;;
  grid)
    STORE=${2:?store}; OUT=${3:?out}; PER=${4:-1}; SPLIT=${5:-train}
    scorer_env
    mkdir -p "$OUT"
    ls "$STORE"/*.h5 | sort | awk -v a=$((TASK * PER)) -v n="$PER" 'NR > a && NR <= a + n' | while read -r f; do
      [ -f "$f.done" ] || { echo "not finished: $f" >&2; continue; }
      python "$X/code/shrink_train.py" grid --core "$f" --tables "$TABLES" --avg-ctl "$AVGCTL" \
        --truth-root "$TRUTH" --cache "$X/truth_cache" --chroms "$CHROMS" --out "$OUT" --split "$SPLIT"
    done ;;
  score)
    TAG=${2:?tag}; WEIGHTS=${3:?weights}; FITS=${4:?fits}
    scorer_env
    TRACK=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$W/targets.tsv")
    for WT in $WEIGHTS; do
      FS=$SLURM_TMPDIR/fused_$WT
      RD=$RIDGE; [ "$WT" = 1 ] && RD=-
      python -m tools.t434.fusion blend --store "$W/store_view" --run base_mm_nd_trainonly --split val \
        --chroms "$CHROMS" --weight "$WT" --out "$FS" --targets "$W/targets.tsv" --task-id "$TASK" --ridge "$RD"
      for NAME in $FITS; do
        A=${NAME}_w$WT
        S=$X/$TAG/scores/$A/$TRACK.tsv
        [ -s "$S" ] && { echo "skip $A $TRACK"; continue; }
        t0=$(date +%s)
        OUT=$SLURM_TMPDIR/r_$A
        python -m tools.t434.recipe materialize --recipe "$R/recipe/recipe_v1.json" \
          --store /scratch/mforooz/t434/cores --fused-store "$FS" --targets "$W/targets.tsv" --task-id "$TASK" \
          --truth validation --tables "$TABLES" --avg-ctl "$AVGCTL" \
          --loco-fits "$X/fits/$NAME.json" --cap-override inf --rho-scale 1 --chroms "$CHROMS" --out "$OUT"
        mkdir -p "$X/$TAG/scores/$A" "$X/$TAG/json/$A"
        python "$X/code/xcell_attn.py" score --npy "$OUT/raw/$TRACK/$TRACK.npy" --track "$TRACK" --arm "$A" \
          --chroms "$CHROMS" --out "$S.tmp"
        cp "$OUT/raw/$TRACK/$TRACK.npy.json" "$X/$TAG/json/$A/"
        mv "$S.tmp" "$S"; rm -rf "$OUT"
        echo "TIMING $TRACK $A s=$(($(date +%s) - t0))"
      done
      rm -rf "$FS"
    done ;;
  ridge)             # array task i = libraries i*PER .. of $X/share/targets.tsv: the ridge with the fold's tables
    PER=${2:-1}
    scorer_env
    for i in $(seq $((TASK * PER)) $((TASK * PER + PER - 1))); do
      python -m tools.t434.fusion ridge --targets "$X/share/targets.tsv" --task-id "$i" \
        --tables "$CAL/tables_fold0/measurements.tsv" --average "$CAL/average_fold0.h5" \
        --ontology "$R/../t409/ontology.tsv" --chroms "$CHROMS" --out "$X/share/ridge"
    done
    ls "$X/share/ridge/rows" | tail -n 20 ;;
  share)             # array task i = cores i*PER .. : every share and factor, the board's measures
    PER=${2:-1}
    scorer_env
    mkdir -p "$X/share/scores"
    ls "$X"/cores/run_fold0/seed0/train/*.h5 | sort | awk -v a=$((TASK * PER)) -v n="$PER" 'NR > a && NR <= a + n' | while read -r f; do
      python "$X/code/shrink_train.py" share --core "$f" --ridge "$X/share/ridge" --tables "$TABLES" \
        --avg-ctl "$AVGCTL" --cache "$X/truth_cache" --chroms "$CHROMS" --out "$X/share/scores"
    done ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
