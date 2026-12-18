#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_f2dev
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=2:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_fresh2/logs/dev_%A_%a.out
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
C=$SCRATCH/epi4d_caonly; F2=$SCRATCH/epi4d_fresh2; PY=$C/venv/bin/python
read -r P DATA SRX < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$JOBS")
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2 NUMBA_CACHE_DIR=$F2/tmp/numba
$PY $F2/code/fresh2_decoder_dev.py --pair-tsv $P --srx $SRX --data $DATA --out $F2/dev/$SRX.dev.tsv --chroms chr8,chr21 --lo -30 --hi 30
