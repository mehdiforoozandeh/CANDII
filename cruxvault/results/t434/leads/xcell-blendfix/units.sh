#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --mem=4000M
#SBATCH --cpus-per-task=1
#SBATCH --time=0:15:00
set -euo pipefail
X=/scratch/mforooz/t434/leads/xcell-blendfix
set +eu; source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack || exit 3; set -eu
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/v"; source "$SLURM_TMPDIR/v/bin/activate"; pip install -q --no-index h5py
python $X/code/units.py > $X/units.txt
echo done
