#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12000M
#SBATCH --output=/scratch/mforooz/t406/F1/logs/%A_%a.out
set -euo pipefail
ROOT=/scratch/mforooz/t406/F1
module load python/3.11 scipy-stack >/dev/null 2>&1
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install -q --no-index pyBigWig
python "$ROOT/code/blindtruth.py" run --list "$ROOT/list.tsv" --task-id "$SLURM_ARRAY_TASK_ID" --out "$ROOT/out"
