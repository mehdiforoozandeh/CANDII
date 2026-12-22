#!/bin/bash
# t434 cross-cell attention in place of the ridge (PI order 2026-12-18). Runs ON Fir; submitted
# only by slurm/t434/submit_xcell_attn.sh. Code: the kit (read-only repo code) plus
# $X/code/xcell_attn.py (tools/t434/xcell_attn.py of this branch). Writes only under $X.
#
#   xcell_attn_job.sh fit <kit> <chroms>      prep the training sample, train the three variants,
#                                             predict every validation target on <chroms>, merge
#   xcell_attn_job.sh predict <kit> <variant> array task i = chromosome i of all 23 (genome-wide)
#   xcell_attn_job.sh merge <kit> <variant>   genome-wide parts -> pred/full/counts/<track>.h5
#   xcell_attn_job.sh score <kit> <chroms> <tag> "<arms>"
#       array task i = target i. Each arm "<name>:<weight>:<ridge dir>" is blended
#       (tools.t434.fusion blend), rendered (tools.t434.recipe materialize, no ceiling, fitted
#       rho, as the model-share sweep) and scored on <chroms> with the frozen scorer's measures
#       -> $X/<tag>/scores/<name>/<track>.tsv
#   xcell_attn_job.sh split <kit> <chroms> <tag> "<arms>"
#       as score, after fitting the ridge of target i with nested predictor groups
#       ($X/code/ridge_split.py -> $X/ridge_split/view_<set>)
#   xcell_attn_job.sh board <kit> <tag> "<arms>" <fill entry>
#       genome-wide only: array task i = target i; each arm is rendered genome-wide and scored by
#       the frozen scorer exactly as slurm/t434/capsweep_job.sh does -> $X/<tag>/<name>/scores
#   xcell_attn_job.sh collect <kit> <tag> "<names>" <fill entry>   the board of each arm
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}; KIT=${2:?kit}
TASK=${SLURM_ARRAY_TASK_ID:-0}
X=/scratch/mforooz/t434/xcell_attn
W=/scratch/mforooz/t434/valboard
STORE=/scratch/mforooz/t434/cores
RUN=base_mm_nd_trainonly
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
AVERAGE=/scratch/mforooz/onion/aux/eic_v1_3_average.h5
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
R=cruxvault/results/t434
XA="python $X/code/xcell_attn.py"
echo "=== t434 xcell_attn $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_x"
source "$SLURM_TMPDIR/venv_x/bin/activate"
case "$MODE" in fit|predict) pip install -q --no-index h5py torch ;; *) pip install -q --no-index h5py ;; esac
cd "$KIT"
export PYTHONPATH="$KIT/src:$KIT"
render() {  # render <arm name> <weight> <ridge dir> <chroms> <out dir>: blend + materialize target $TASK
  local FS=$SLURM_TMPDIR/fused_$1
  python -m tools.t434.fusion blend --store "$W/store_view" --run $RUN --split val \
    --chroms "$4" --weight "$2" --out "$FS" --targets "$W/targets.tsv" --task-id "$TASK" --ridge "$3"
  python -m tools.t434.recipe materialize --recipe "$R/recipe/recipe_v1.json" \
    --store "$STORE" --fused-store "$FS" --targets "$W/targets.tsv" --task-id "$TASK" \
    --truth validation --tables "$TABLES" --avg-ctl "$AVGCTL" \
    --loco-fits "$R/valboard/fits/loco_late.json" --cap-override inf --rho-scale 1 --chroms "$4" --out "$5"
  rm -rf "$FS"
}
case "$MODE" in
  fit)
    CHROMS=${3:?chroms}
    T=$((${SLURM_CPUS_PER_TASK:-3} / 3)); [ "$T" -ge 1 ] || T=1
    [ -s "$X/sample.npz" ] || $XA prep --tables "$TABLES/measurements.tsv" --average "$AVERAGE" \
      --chroms chr1,chr8,chr21 --n-sample 300000 --out "$X/sample.npz"
    for V in measured onto emb; do
      [ -s "$X/model_$V/model.pt" ] || SLURM_CPUS_PER_TASK=$T OMP_NUM_THREADS=$T $XA train \
        --sample "$X/sample.npz" --variant $V --ontology "$R/../t409/ontology.tsv" --out "$X/model_$V" &
    done
    wait
    for V in measured onto emb; do
      [ -s "$X/model_$V/model.pt" ] || { echo "no model $V" >&2; exit 1; }
      cat "$X/model_$V/train.json"
      ( SLURM_CPUS_PER_TASK=$T OMP_NUM_THREADS=$T $XA predict --model "$X/model_$V/model.pt" \
          --tables "$TABLES/measurements.tsv" --average "$AVERAGE" --targets "$W/targets.tsv" \
          --chroms "$CHROMS" --out "$X/pred_$V" \
        && $XA merge --targets "$W/targets.tsv" --chroms "$CHROMS" --out "$X/pred_$V" ) &
    done
    wait
    for V in measured onto emb; do
      n=$(ls "$X/pred_$V/pred/full/counts" | wc -l); f=$(ls "$X/pred_$V/rows" | wc -l)
      echo "pred_$V: $n targets predicted, $f without a prediction"
      [ $((n + f)) = 43 ] || exit 1
    done ;;
  predict)
    V=${3:?variant}
    $XA predict --model "$X/model_$V/model.pt" --tables "$TABLES/measurements.tsv" \
      --average "$AVERAGE" --targets "$W/targets.tsv" --chroms all --task-id "$TASK" --out "$X/gw_$V" ;;
  merge)
    V=${3:?variant}
    $XA merge --targets "$W/targets.tsv" --chroms all --out "$X/gw_$V" ;;
  split|score)
    CHROMS=${3:?chroms}; TAG=${4:?tag}; ARMS=${5:?arms}
    if [ "$MODE" = split ]; then   # the ridge with nested predictor groups, then its arms
      python "$X/code/ridge_split.py" --targets "$W/targets.tsv" --task-id "$TASK" \
        --tables "$TABLES/measurements.tsv" --average "$AVERAGE" \
        --ontology "$R/../t409/ontology.tsv" --chroms "$CHROMS" --out "$X/ridge_split"
    fi
    TRACK=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$W/targets.tsv")
    for arm in $ARMS; do
      IFS=: read -r NAME WT RD <<< "$arm"
      S=$X/$TAG/scores/$NAME/$TRACK.tsv
      [ -s "$S" ] && { echo "skip $NAME $TRACK"; continue; }
      t0=$(date +%s)
      OUT=$SLURM_TMPDIR/r_$NAME
      render "$NAME" "$WT" "$RD" "$CHROMS" "$OUT"
      mkdir -p "$X/$TAG/scores/$NAME" "$X/$TAG/json/$NAME"
      $XA score --npy "$OUT/raw/$TRACK/$TRACK.npy" --track "$TRACK" --arm "$NAME" \
        --chroms "$CHROMS" --out "$S.tmp"
      cp "$OUT/raw/$TRACK/$TRACK.npy.json" "$X/$TAG/json/$NAME/"
      mv "$S.tmp" "$S"; rm -rf "$OUT"
      echo "TIMING $TRACK $NAME s=$(($(date +%s) - t0))"
    done ;;
  board)
    TAG=${3:?tag}; ARMS=${4:?arms}
    row=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1, $2, $3}' "$W/entry.tsv")
    read -r TRACK ROWKIND J <<< "$row"
    [ "$ROWKIND" = model ] || { echo "task $TASK: $TRACK is not a model row"; exit 0; }
    TASK=$J
    for arm in $ARMS; do
      IFS=: read -r NAME WT RD <<< "$arm"
      OUT=$X/$TAG/$NAME; S=$OUT/scores/validation_$TRACK.tsv
      [ -s "$S" ] && { echo "skip $NAME $TRACK"; continue; }
      t0=$(date +%s)
      render "$NAME" "$WT" "$RD" all "$OUT"
      python - "$OUT" "$TRACK" <<'PY'
import sys
from pathlib import Path
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
out, track = Path(sys.argv[1]), sys.argv[2]
SE.score(out, "validation", track, out / "raw" / track / f"{track}.npy")
PY
      [ -s "$S" ] || { echo "$TRACK $NAME: no score file" >&2; exit 1; }
      rm -f "$OUT/raw/$TRACK/$TRACK.npy"
      echo "TIMING $TRACK $NAME s=$(($(date +%s) - t0))"
    done ;;
  collect)
    TAG=${3:?tag}; NAMES=${4:?names}; FILL=${5:?fill entry}
    for NAME in $NAMES; do
      OUT=$X/$TAG/$NAME
      n=$(ls "$OUT"/scores/validation_C*M*.tsv 2>/dev/null | wc -l)
      [ "$n" -ge 43 ] || { echo "$NAME: $n of 43 model scores" >&2; exit 1; }
      for t in C34M02 C50M02; do ln -sfn "$FILL/scores/validation_$t.tsv" "$OUT/scores/validation_$t.tsv"; done
      python -c 'import sys
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
sys.exit(SE.main(sys.argv[1:]))' collect --out "$OUT" --board validation
      echo "collected $NAME: $(sed -n 5p "$OUT/SUMMARY.md")"
    done ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
