#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=2
#SBATCH --mem=16000M
#SBATCH --time=1:00:00
set -euo pipefail
set +u; module load python/3.10.13; set -u
virtualenv --no-download "$SLURM_TMPDIR/venv" >/dev/null
source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q numpy h5py
python3 "$1" "$2" "$3" "$4"
