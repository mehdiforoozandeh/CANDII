#!/bin/bash
#SBATCH --job-name=t412-C24r3-gcfit
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C24r3/%x-%j.out
# Round-3 measurement (t412 plan v6, chunk C24r3): GC and mappability response of the fold-free
# Average against single real training tracks, chr21 (D32). Writes gc_avg_fit.json.
#   cd /project/compbio-lab/mfa76/t412/code_v6_C24r3; sbatch cruxvault/results/t412_v6_r3/fit_job.sh
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C24r3
DATA=$T/data
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
R=$CODE/cruxvault/results/t412_v6_r3
OUT=$T/v6_work/C24r3
mkdir -p "$OUT"; cd "$CODE"
export PYTHONPATH=$CODE/src:$CODE/tools
[ -s "$OUT/gc_avg_fit.json" ] || $PY "$R/gc_avg_fit.py" --real "$DATA/tables/eic_v1_3_2_c3" \
  --average "$DATA/aux/eic_v1_3_1_c3_xpe_average.h5" \
  --features "$DATA/aux/t412_covstudy_features_xpe.h5" \
  --exclude "$CODE/tools/t412/pefold_exclude.txt" --priors "$CODE/tools/t412/priors_v6_r2.json" \
  --depths "$R/depths.json" --out "$OUT/gc_avg_fit.json" --chroms chr21 \
  --workers "${SLURM_CPUS_PER_TASK:-16}"
echo "C24R3_FIT_DONE $(date -Is)"
