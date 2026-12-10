#!/bin/bash
#SBATCH --job-name=t412-qc2-effects
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=/project/compbio-lab/mfa76/slurm-logs/%x-%j.out
# CPU job: QC v2 covariate-effect reference (tools/t412/qc2_effects.py reference) on the real
# EIC table, or (MODE=score) the effect check of one synthetic set against that reference.
# Solar, from the chunk's own code dir (never an existing code_* dir):
#   cd /project/compbio-lab/mfa76/t412/code_v6_C15
#   sbatch tools/t412/qc2_effects_job.sh                       # reference -> $OUT
#   MODE=score SYN=<tables dir> REF=<effects_ref.json> OUT=<dir> sbatch tools/t412/qc2_effects_job.sh
# Env (exported in the shell, then plain sbatch): MODE (reference | score), OUT, CHROMS (chr21),
# REAL, FEATURES, EXCLUDE, SYN, REF, CODE (default $SLURM_SUBMIT_DIR).
set -euo pipefail
CODE=${CODE:-$SLURM_SUBMIT_DIR}
D=${DATA:-/project/compbio-lab/mfa76/t412/data}
PY=${PY:-/project/compbio-lab/mfa76/envs/t412/bin/python}
MODE=${MODE:-reference}
REAL=${REAL:-$D/tables/eic_v1_3_2_c3}
FEATURES=${FEATURES:-$D/aux/t412_covstudy_features_xpe.h5}
EXCLUDE=${EXCLUDE:-$CODE/tools/t412/pefold_exclude.txt}
CHROMS=${CHROMS:-chr21}
OUT=${OUT:-/project/compbio-lab/mfa76/t412/v6_work/C15/ref}
export PYTHONPATH=$CODE/src:$CODE/tools
export T412_GIT_SHA=$(cat "$CODE/VERSION" 2>/dev/null || echo unknown)
mkdir -p "$OUT"
echo "job $SLURM_JOB_ID mode $MODE code $CODE sha $T412_GIT_SHA out $OUT $(date)"
if [ "$MODE" = reference ]; then
  "$PY" "$CODE/tools/t412/qc2_effects.py" reference --real "$REAL" --features "$FEATURES" \
      --exclude "$EXCLUDE" --out "$OUT" --chroms "$CHROMS" --workers "${SLURM_CPUS_PER_TASK:-1}"
else
  "$PY" "$CODE/tools/t412/qc2_effects.py" score --reference "$REF" --synthetic "$SYN" \
      --features "$FEATURES" --exclude "$EXCLUDE" --out "$OUT" --chroms "$CHROMS" \
      --workers "${SLURM_CPUS_PER_TASK:-1}"
fi
echo "done $(date)"
