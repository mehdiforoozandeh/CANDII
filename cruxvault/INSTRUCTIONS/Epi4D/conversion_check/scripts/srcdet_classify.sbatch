#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_srcdet_cls
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000M
#SBATCH --time=3:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_srcdet/logs/cls_%j.out
# SOURCE_DETECTION.md. Leave-one-pair-out classifiers on all feature files (srcdet_classify.py).
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
S=$SCRATCH/epi4d_srcdet; PY=$SCRATCH/epi4d_caonly/venv/bin/python
export OMP_NUM_THREADS=8
echo "start $(date)"; ls $S/feat | wc -l
$PY $S/code/srcdet_classify.py $S/code/srcdet_pairs.tsv $S/feat $S/results
echo "end $(date)"
