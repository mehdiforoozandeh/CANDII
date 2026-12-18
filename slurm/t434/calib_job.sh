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
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T OPENBLAS_NUM_THREADS=$T EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_c"
source "$SLURM_TMPDIR/venv_c/bin/activate"
pip install -q --no-index h5py torch
export PYTHONPATH="$KIT/src:$KIT/tools:$KIT"
cd "$KIT"
F=$X/feat/seed$SEED; H=$X/heads/seed$SEED; S=$X/scores/seed$SEED
case "$MODE" in
  probe)
    [ -s "$LIBS" ] || $CH libs --run "$RUN" --evalset "$EV" --out "$LIBS"
    mkdir -p $X/probe
    $CH step1 --run "$RUN" --evalset "$EV" --libs "$LIBS" --task 0 --n-regions 1 --out $X/probe --threads $T
    $CH extract --run "$RUN" --evalset "$EV" --libs "$LIBS" --task 0 --out $X/probe/feat --threads $T \
      --store "$STORE" --limit-tiles 32
    $CH extract --run "$RUN" --evalset "$EV" --libs "$LIBS" --task 60 --out $X/probe/feat --threads $T \
      --train-windows 16
    cat $X/probe/feat/*/meta.json | head -c 3000; echo ;;
  step1)
    mkdir -p $X/step1/seed$SEED
    $CH step1 --run "$RUN" --evalset "$EV" --libs "$LIBS" --task "$TASK" --n-regions ${NREG:-32} \
      --out $X/step1/seed$SEED --threads $T ;;
  extract)
    mkdir -p $F
    $CH extract --run "$RUN" --evalset "$EV" --libs "$LIBS" --task "$TASK" --out $F --threads $T \
      --store "$STORE" --train-windows ${TRAIN_WINDOWS:-48} ;;
  fit)
    $CH fit --feat $F --libs "$LIBS" --out $H --threads $T --seed $SEED ${HEADS:+--heads $HEADS} ;;
  score)
    $CH score --feat $F --heads $H --evalset "$EV" --libs "$LIBS" --task "$TASK" --out $S \
      --threads $T --check-closed-form ;;
  board)
    $CH board --scores $S --evalset "$EV" --out $S/board.json ;;
  *) echo "mode $MODE?" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
