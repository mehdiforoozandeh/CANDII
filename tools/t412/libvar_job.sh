#!/bin/bash
#SBATCH --job-name=t412-libvar
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C16/logs/%x-%j.out
# CPU job (Solar): fit the library variation around the per-assay Average (tools/t412/libvar.py
# fit, chr8), validate it on held-out val cells (validate, chr21; arms average, fitted, null)
# and write LIBVAR.md. Plan v6, chunk C16. Run from the synced code directory:
#   cd /project/compbio-lab/mfa76/t412/code_v6_C16 && sbatch tools/t412/libvar_job.sh
# Env (exported in the shell, then plain sbatch): CODE, OUT, STEPS (default "fit validate report").
set -euo pipefail
CODE=${CODE:-/project/compbio-lab/mfa76/t412/code_v6_C16}
D=/project/compbio-lab/mfa76/t412/data
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
OUT=${OUT:-/project/compbio-lab/mfa76/t412/v6_work/C16/out}
STEPS=${STEPS:-fit validate report}
REAL=$D/tables/eic_v1_3_2_c3/measurements.tsv
AVG=$D/aux/eic_v1_3_1_c3_xpe_average.h5
FEAT=$D/aux/t412_covstudy_features_xpe.h5
XFOLD=$CODE/tools/t412/pefold_exclude.txt
export PYTHONPATH=$CODE/src:$CODE/tools
export T412_GIT_SHA=$(cat "$CODE/VERSION")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$OUT"
cd "$CODE"
echo "start $(date) job ${SLURM_JOB_ID:-none} sha $T412_GIT_SHA steps: $STEPS"
for s in $STEPS; do
  case $s in
    fit) $PY tools/t412/libvar.py fit --table "$REAL" --average "$AVG" --features "$FEAT" \
           --exclude "$XFOLD" --check-table "$D/tables/eic_v1_3_1_c3/measurements.tsv" \
           --out "$OUT" --chroms chr8 --workers "${SLURM_CPUS_PER_TASK:-8}" ;;
    validate) $PY tools/t412/libvar.py validate --params "$OUT/libvar_params.json" \
           --table "$REAL" --average "$AVG" --features "$FEAT" --exclude "$XFOLD" \
           --out "$OUT" --chroms chr21 --n-syn 8 --seed-sets 0,1 \
           --workers "${SLURM_CPUS_PER_TASK:-8}" ;;
    report) $PY tools/t412/libvar.py report --dir "$OUT" ;;
  esac
  echo "step $s done $(date)"
done
echo "DONE $(date)"
