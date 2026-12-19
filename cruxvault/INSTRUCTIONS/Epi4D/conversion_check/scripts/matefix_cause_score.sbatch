#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_matefix_cscore
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000M
#SBATCH --time=1:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_matefix/logs/cscore_%j.out
# MATEFIX.md section 2. Scores the cause-test arms with the LOPO main classifier (matefix_cause_score.py).
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
S=$SCRATCH/epi4d_srcdet; MF=$SCRATCH/epi4d_matefix; PY=$SCRATCH/epi4d_caonly/venv/bin/python
export OMP_NUM_THREADS=8
$PY $MF/code/matefix_cause_score.py $S/code/srcdet_pairs.tsv $S/feat $MF/cause $MF/results/matefix_cause.tsv
