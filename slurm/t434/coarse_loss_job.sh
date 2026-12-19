#!/bin/bash
# t434 coarse-scale loss lead. Runs ON Fir from a kit; submitted only by
# slurm/t434/submit_coarse_loss.sh. Writes only under $X.
#
#   coarse_loss_job.sh probe <kit>    loss magnitudes of the unchanged model (seed 0) on training
#                                     batches -> $X/probe.json (tools.t434.coarse_loss probe)
#   coarse_loss_job.sh base <kit>     the unchanged model, seed 0: render + score every pilot
#                                     target in turn -> $X/scores/base_s0/<track>.tsv
#   coarse_loss_job.sh baseseed <kit> <k>   the same for seed k of the unchanged model
#                                     -> $X/scores/base_s<k>/<track>.tsv
#   coarse_loss_job.sh arm <kit>      array task i = target i: core predict of the coarse-loss run
#                                     on the pilot chromosomes, then render + score
#                                     -> $X/scores/coarse_s0/<track>.tsv
# Rendering: tools.t434.recipe materialize with the lead's recipe copies (no cross-cell blend,
# no ceiling, the leave-one-cell-out height fit), the model-alone path of the board.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}; KIT=${2:?kit}
TASK=${SLURM_ARRAY_TASK_ID:-0}
X=/scratch/mforooz/t434/leads/coarse-loss
W=/scratch/mforooz/t434/valboard
O=/project/def-maxwl/mforooz/ONION
TABLES=$O/tables/eic_v1_3
EV=$O/eval/eic_v1_3/evalset.json
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
R=cruxvault/results/t434
L=$R/leads/coarse-loss
CHROMS=chr1,chr8,chr21
ARMRUN=$X/runs/base_mm_nd_trainonly_coarse/seed0
echo "=== t434 coarse_loss $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
source "$SLURM_TMPDIR/venv_kit/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONPATH="$KIT/src:$KIT" PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 \
  OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=fir
render_score() {  # render_score <arm name> <recipe> <task id> [store, default $X/store]
  local track out s t0 store=${4:-$X/store}
  track=$(awk -F'\t' -v i="$3" 'NR == i + 2 {print $1}' "$W/targets.tsv")
  s=$X/scores/$1/$track.tsv
  [ -s "$s" ] && { echo "skip $1 $track"; return 0; }
  t0=$(date +%s)
  out=$SLURM_TMPDIR/r_$1
  python -m tools.t434.recipe materialize --recipe "$2" --store "$store" \
    --targets "$W/targets.tsv" --task-id "$3" --truth validation --tables "$TABLES" \
    --avg-ctl "$AVGCTL" --loco-fits "$R/valboard/fits/loco_late.json" --cap-override inf \
    --rho-scale 1 --chroms "$CHROMS" --out "$out"
  mkdir -p "$X/scores/$1" "$X/json/$1"
  python -m tools.t434.coarse_loss score --npy "$out/raw/$track/$track.npy" --track "$track" \
    --arm "$1" --chroms "$CHROMS" --out "$s.tmp"
  cp "$out/raw/$track/$track.npy.json" "$X/json/$1/"
  mv "$s.tmp" "$s"; rm -rf "$out"
  echo "TIMING $track $1 s=$(($(date +%s) - t0))"
}
case "$MODE" in
  probe)
    python -m tools.t434.coarse_loss probe --run "$O/runs_t434/base_mm_nd_trainonly/seed0" \
      --tables "$TABLES" --batches 16 --out "$X/probe.json" ;;
  gradcheck)  # <kit> <unchanged|coarse>: the no-training gradient check on one trained run
    case "${3:?which run}" in
      unchanged) RUN=$O/runs_t434/base_mm_nd_trainonly/seed0 ;;
      coarse) RUN=$ARMRUN ;;
      *) echo "gradcheck: unchanged or coarse" >&2; exit 2 ;;
    esac
    python -m tools.t434.coarse_loss gradcheck --run "$RUN" --tables "$TABLES" --batches 16 \
      --out "$X/gradcheck_$3.tsv" ;;
  base)
    n=$(($(wc -l < "$W/targets.tsv") - 1))
    for i in $(seq 0 $((n - 1))); do render_score base_s0 "$L/recipe_base.json" "$i"; done ;;
  baseseed)   # the unchanged model, seed k (the seed-to-seed noise): <kit> <seed> [chroms] [tag]
    K=${3:?seed}; CHROMS=${4:-$CHROMS}; TAG=${5:-}
    n=$(($(wc -l < "$W/targets.tsv") - 1))
    for i in $(seq 0 $((n - 1))); do
      render_score "base_s$K$TAG" "$L/recipe_base.json" "$i" "$X/store_s$K"
    done ;;
  armsub)     # a coarse-loss run on a chromosome subset, its own store:
              # <kit> <chroms> <tag> [run name] [arm label]. A run other than the first coarse run
              # gets the store $X/store_<label><tag>; the renderer reads it through the name of
              # the first run (recipe_coarse.json), by a link to this run's seed 0.
    CHROMS=${3:?chroms}; TAG=${4:?tag}; RN=${5:-base_mm_nd_trainonly_coarse}; LAB=${6:-coarse}
    ST=$X/store$TAG
    [ "$LAB" = coarse ] || ST=$X/store_$LAB$TAG
    ARMRUN=$X/runs/$RN/seed0
    # a 7th argument `partial` predicts from the checkpoint of an unfinished run (the shape gate)
    [ -s "$ARMRUN/DONE" ] || [ "${7:-}" = partial ] || { echo "$ARMRUN has no DONE" >&2; exit 2; }
    mkdir -p "$ST/$RN/seed0/val"
    if [ "$RN" = base_mm_nd_trainonly_coarse ]; then
      ln -sfn seed0 "$ST/$RN/ens_arithmetic"
    else
      mkdir -p "$ST/base_mm_nd_trainonly_coarse"
      ln -sfn "../$RN/seed0" "$ST/base_mm_nd_trainonly_coarse/ens_arithmetic"
    fi
    track=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$W/targets.tsv")
    core=$ST/$RN/seed0/val/$track.h5
    if [ ! -e "$core.done" ]; then
      python -m tools.t434.core predict --kit "$KIT" --run "$ARMRUN" --tables "$TABLES" \
        --evalset "$EV" --split val --targets "$W/targets.tsv" --task-id "$TASK" \
        --chroms "$CHROMS" --out "$ST"
    fi
    render_score "${LAB}_s0$TAG" "$L/recipe_coarse.json" "$TASK" "$ST" ;;
  arm)
    track=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$W/targets.tsv")
    core=$X/store/base_mm_nd_trainonly_coarse/seed0/val/$track.h5
    if [ ! -e "$core.done" ]; then
      python -m tools.t434.core predict --kit "$KIT" --run "$ARMRUN" --tables "$TABLES" \
        --evalset "$EV" --split val --targets "$W/targets.tsv" --task-id "$TASK" \
        --chroms "$CHROMS" --out "$X/store"
    fi
    render_score coarse_s0 "$L/recipe_coarse.json" "$TASK" ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
