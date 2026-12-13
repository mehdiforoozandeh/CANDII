#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000M
#SBATCH --time=3:00:00
#SBATCH --job-name=t412_subset
#SBATCH --output=/scratch/mforooz/t412/logs/subset_%j.out
set -euo pipefail
CODE=/scratch/mforooz/t412/subset_code
OUT=/scratch/mforooz/t412/subset
PY=/project/def-maxwl/mforooz/candi_venv/bin/python
export PYTHONPATH=$CODE/src:$CODE/tools PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
cd "$CODE"
echo "=== t412 subset job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
S="$PY tools/t412/subset.py"
$S build    --out $OUT --workers 8 --index $CODE/cruxvault/results/t406/sparse/tracks_sparse.tsv
$S average  --out $OUT
$S manifest --out $OUT --workers 8
$S verify   --out $OUT --workers 8 --smoke --index $CODE/cruxvault/results/t406/sparse/tracks_sparse.tsv
du -sh $OUT; find $OUT -type f | wc -l
echo "=== done $(date -u)"
