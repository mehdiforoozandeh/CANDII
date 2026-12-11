#!/bin/bash
#SBATCH --job-name=t412-C24r6-libvar21
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C24r6/%x-%j.out
# Measurement only (t412 plan v6, C24r6): the library-variation fit of tools/t412/libvar.py
# (unchanged) on chr21, the pilot chromosome of the QC (D32), instead of chr8. Gives per track the
# global enrichment k against the leave-one-out Average (tracks.tsv) and per assay the field
# parameters (libvar_params.json). Written to v6_work/C24r6/libvar_chr21; the fit file
# tools/t412/fits/libvar_params.json is not replaced.
#   cd /project/compbio-lab/mfa76/t412/code_v6_C24r6; sbatch cruxvault/results/t412_v6_r6/libvar_job.sh
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C24r6
D=$T/data
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
OUT=$T/v6_work/C24r6/libvar_chr21
export PYTHONPATH=$CODE/src:$CODE/tools
export T412_GIT_SHA=$(cat "$CODE/VERSION")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$OUT"; cd "$CODE"
[ -s "$OUT/libvar_params.json" ] || $PY tools/t412/libvar.py fit \
  --table "$D/tables/eic_v1_3_2_c3/measurements.tsv" --average "$D/aux/eic_v1_3_1_c3_xpe_average.h5" \
  --features "$D/aux/t412_covstudy_features_xpe.h5" --exclude "$CODE/tools/t412/pefold_exclude.txt" \
  --check-table "$D/tables/eic_v1_3_1_c3/measurements.tsv" --out "$OUT" --chroms chr21 \
  --workers "${SLURM_CPUS_PER_TASK:-8}"
echo "C24R6_LIBVAR_DONE $(date -Is)"
