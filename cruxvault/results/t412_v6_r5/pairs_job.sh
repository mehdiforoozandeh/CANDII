#!/bin/bash
#SBATCH --job-name=t412-C24r5-pairs
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C24r5/%x-%j.out
# Round 5 (t412 plan v6, C24r5): the ATAC mate-offset fit (atac_pairs.py), chr21 only.
#   cd /project/compbio-lab/mfa76/t412/code_v6_C24r5; sbatch cruxvault/results/t412_v6_r5/pairs_job.sh
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C24r5
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
OUT=$T/v6_work/C24r5/atac_pairs.json
[ -s "$OUT" ] || $PY $CODE/cruxvault/results/t412_v6_r5/atac_pairs.py \
  --tables $T/data/tables/eic_v1_3_2_c3 --exclude $CODE/tools/t412/pefold_exclude.txt --out "$OUT"
echo "C24R5_PAIRS_DONE $(date -Is)"
