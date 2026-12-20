#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_matefix_cls
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000M
#SBATCH --time=3:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_matefix/logs/cls_%j.out
# MATEFIX.md section 5. The source-detection test of SOURCE_DETECTION.md, unchanged code (srcdet_classify.py) and the
# same pair table (PAIRS; default the table of SOURCE_DETECTION.md). OUTD: output folder.
# Feature folder $MF/feat: new features for the rebuilt pairs; the old feature file for every pair not rebuilt
# (single-end pairs, whose tracks do not change).
exec 2>&1
set -euo pipefail
S=$SCRATCH/epi4d_srcdet; MF=$SCRATCH/epi4d_matefix; PY=$SCRATCH/epi4d_caonly/venv/bin/python
export OMP_NUM_THREADS=8
echo "start $(date)"; ls $MF/feat | wc -l

PAIRS=${PAIRS:-$S/code/srcdet_pairs.tsv}; OUTD=${OUTD:-$MF/srcdet}; mkdir -p $OUTD
$PY $S/code/srcdet_classify.py $PAIRS $MF/feat $OUTD
echo "end $(date)"
