#!/bin/bash
# t434 calibration lead: forward-pass condition check and output heads on the frozen trunk.
# Runs ON Fir. Code: the kit T434C30 (read-only repo code) plus $X/code/calib_head.py
# (tools/t434/calib_head.py of branch exp/t434-lead-calibration). Writes only under $X.
#   calib_job.sh probe                 libraries table + a short timing of both forward modes
#   calib_job.sh step1 <seed>          array task i = step-1 library i
#   calib_job.sh extract <seed>        array task i = library i (features for the heads)
#   calib_job.sh fit <seed>            fit the heads on training libraries, held-out report
#   calib_job.sh score <seed>          array task i = validation target i
#   calib_job.sh board <seed>          macro over assays
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}; SEED=${2:-0}
TASK=${SLURM_ARRAY_TASK_ID:-0}
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
X=/scratch/mforooz/t434/leads/calibration
RUN=/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed$SEED
EV=/project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json
STORE=/scratch/mforooz/onion/pred_store/runs_t434/base_mm_nd_trainonly/same_view/seed$SEED
LIBS=$X/libs.tsv
CH="python $X/code/calib_head.py"
T=${SLURM_CPUS_PER_TASK:-1}
echo "=== t434 calib $MODE seed $SEED job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
set +u; module load python/3.10.13; set -u            # as slurm/t434/core_job.sh kit_env
virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
source "$SLURM_TMPDIR/venv_kit/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T \
  OPENBLAS_NUM_THREADS=$T EIC_CLUSTER=fir
export PYTHONPATH="$KIT/src:$KIT/tools:$KIT"
F=$X/feat/seed$SEED; H=$X/heads/seed$SEED; S=$X/scores/seed$SEED
TAB=""
if [ -n "${FOLD:-}" ]; then      # the trunk trained with fold $FOLD of the training libraries left out
  RUN=$X/fold/run_fold$FOLD/seed$SEED; LIBS=$X/fold/libs_fold$FOLD.tsv; STORE=""
  TAB="--tables $X/fold/tables_fold$FOLD"
  O=$X/fold/out$FOLD; F=$O/feat/seed$SEED; H=$O/heads/seed$SEED; S=$O/scores/seed$SEED
fi
PER=${PER:-1}                         # libraries per array task
FIRST=$((${OFFSET:-0} + TASK * PER))
IDS=$(seq $FIRST $((FIRST + PER - 1)))
case "$MODE" in
  libs)
    $CH libs --run "$RUN" --evalset "$EV" --out "$LIBS"
    awk -F"\t" 'NR>1{n[$4]++; s[$4]+=$5} END{for(k in n) print k, n[k], "step1", s[k]}' "$LIBS" ;;
  probe)
    $CH libs --run "$RUN" --evalset "$EV" --out "$LIBS"
    mkdir -p $X/probe
    $CH step1 --run "$RUN" --evalset "$EV" --libs "$LIBS" --task 0 --n-regions 1 --out $X/probe --threads $T
    $CH extract --run "$RUN" --evalset "$EV" --libs "$LIBS" --task 0 --out $X/probe/feat --threads $T \
      --store "$STORE" --limit-tiles 32
    $CH extract --run "$RUN" --evalset "$EV" --libs "$LIBS" --task 60 --out $X/probe/feat --threads $T \
      --train-windows 16
    cat $X/probe/feat/*/meta.json | head -c 3000; echo ;;
  step1)
    mkdir -p $X/step1/seed$SEED
    $CH step1 --run "$RUN" --evalset "$EV" --libs "$LIBS" --task $FIRST --n-tasks $PER \
      --n-regions ${NREG:-64} --out $X/step1/seed$SEED --threads $T ;;
  step1b)           # imputation condition only, with the mean-accuracy sums; RUNNAME = run folder
    [ -n "${FOLD:-}" ] || RUN=/project/def-maxwl/mforooz/ONION/runs_t434/${RUNNAME:?}/seed$SEED
    D=$X/step1b/${RUNNAME:-fold${FOLD}}${SUF:-}_seed$SEED   # SUF: one folder per role filter (files are named by index)
    mkdir -p $D
    $CH step1 --run "$RUN" --evalset "$EV" --libs "$LIBS" --task $FIRST --n-tasks $PER --imp-only \
      --n-regions ${NREG:-64} --out $D --threads $T $TAB ${ROLE:+--role $ROLE} ;;
  foldlibs)
    $CH libs --run "$RUN" --evalset "$EV" --out "$LIBS" $TAB --fold $X/fold/fold$FOLD.tsv
    awk -F"\t" 'NR>1{n[$4]++; s[$4]+=$5} END{for(k in n) print k, n[k], "step1", s[k]}' "$LIBS" ;;
  extract)
    mkdir -p $F
    $CH extract --run "$RUN" --evalset "$EV" --libs "$LIBS" --task $FIRST --n-tasks $PER --out $F \
      --threads $T --store "$STORE" --train-windows ${TRAIN_WINDOWS:-48} $TAB ${ROLE:+--role $ROLE} ;;
  fit)
    $CH fit --feat $F --libs "$LIBS" --out $H --threads $T --seed $SEED ${HEADS:+--heads $HEADS} \
      ${EPOCHS:+--epochs $EPOCHS} ${FIT_ROLE:+--fit-role $FIT_ROLE} \
      ${HELD_EVERY:+--held-every $HELD_EVERY} ;;
  score)
    for i in $IDS; do
      $CH score --feat $F --heads $H --evalset "$EV" --libs "$LIBS" --task $i --out $S \
        --threads $T --check-closed-form ${ARMS:+--arms $ARMS}
    done ;;
  board)
    $CH board --scores $S --evalset "$EV" --out $S/board.json ;;
  *) echo "mode $MODE?" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
