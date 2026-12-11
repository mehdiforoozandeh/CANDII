#!/bin/bash
#SBATCH --job-name=t412-realism2
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --output=/project/compbio-lab/mfa76/slurm-logs/%x-%j.out
# CPU job (Solar): QC v2 realism check (tools/t412/realism2.py; plan v6, chunk C13b).
#   cd $CODE && sbatch tools/t412/realism2_job.sh                          # calibrate
#   MODE=run SET=v4_small sbatch tools/t412/realism2_job.sh                # score one set
# Env (exported in the shell, then plain sbatch; defaults below):
#   MODE         calibrate | run
#   CODE         synced code dir with a VERSION file (default $SLURM_SUBMIT_DIR)
#   WORK         output root; calibrate -> $WORK/calibration, run -> $WORK/$SET
#   SET          synthetic set under $SYN (run only); tables at $SYN/$SET/tables/synth
#   CAL          qc2_calibration.json (run; default $WORK/calibration/qc2_calibration.json)
#   COUNT_MODEL  countmodel.json of the set (run; "" = not run)
#   EFFECTS      effects.json of the set (run; "" = not run)
#   UNWIRED      comma list of unwired components (run; default none)
#   CHROMS       chr21;  SEED 0
# Each mode skips when its output exists.
set -euo pipefail
CODE=${CODE:-$SLURM_SUBMIT_DIR}
DATA=${DATA:-/project/compbio-lab/mfa76/t412/data}
SYN=${SYN:-/project/compbio-lab/mfa76/t412/synth}
WORK=${WORK:-/project/compbio-lab/mfa76/t412/v6_work/C13b}
PY=${PY:-/project/compbio-lab/mfa76/envs/t412/bin/python}
MODE=${MODE:-calibrate}
REAL=${REAL:-$DATA/tables/eic_v1_3_2_c3}
FEATURES=${FEATURES:-$DATA/aux/t412_covstudy_features_xpe.h5}
AVERAGE=${AVERAGE:-$DATA/aux/eic_v1_3_1_c3_xpe_average.h5}
EXCLUDE=${EXCLUDE:-$CODE/tools/t412/pefold_exclude.txt}
ALLOCATION=${ALLOCATION:-$CODE/tools/t412/fits/allocation.json}
CHROMS=${CHROMS:-chr21}
SEED=${SEED:-0}
NW=${SLURM_CPUS_PER_TASK:-8}
export PYTHONPATH=$CODE/src:$CODE/tools
export T412_GIT_SHA=$(cat "$CODE/VERSION")
cd "$CODE"
echo "realism2 job ${SLURM_JOB_ID:-0} mode $MODE set ${SET:-} on $(hostname) code $T412_GIT_SHA $(date)"
case $MODE in
  calibrate)
    OUT=$WORK/calibration; mkdir -p "$OUT"
    [ -s "$OUT/qc2_calibration.json" ] || $PY tools/t412/realism2.py calibrate --real "$REAL" \
      --features "$FEATURES" --exclude "$EXCLUDE" --out "$OUT" --chroms "$CHROMS" \
      --seed "$SEED" --workers "$NW" ;;
  run)
    OUT=$WORK/$SET; mkdir -p "$OUT"
    CAL=${CAL:-$WORK/calibration/qc2_calibration.json}
    extra=()
    [ -n "${COUNT_MODEL:-}" ] && extra+=(--count-model "$COUNT_MODEL")
    [ -n "${EFFECTS:-}" ] && extra+=(--effects "$EFFECTS")
    [ -n "${UNWIRED:-}" ] && extra+=(--unwired "$UNWIRED")
    [ -s "$OUT/qc2.json" ] || $PY tools/t412/realism2.py run --real "$REAL" \
      --synthetic "$SYN/$SET/tables/synth" --features "$FEATURES" --exclude "$EXCLUDE" \
      --calibration "$CAL" --out "$OUT" --average "$AVERAGE" --allocation "$ALLOCATION" \
      --chroms "$CHROMS" --seed "$SEED" --workers "$NW" ${extra[@]+"${extra[@]}"} ;;
  *) echo "unknown MODE $MODE" >&2; exit 2 ;;
esac
echo "done $(date)"
