#!/bin/bash
#SBATCH --account=def-maxwl --gres=none --cpus-per-task=2 --mem=32G --time=1:00:00
#SBATCH --job-name=diag2_entrants --output=/scratch/mforooz/eicx_blind/diag2/entrants_compare/%x_%j.log
# usage: sbatch sub_entrants.sh ranks | sbatch sub_entrants.sh tracks C38M22,C05M17,...
set -euo pipefail
O=/scratch/mforooz/eicx_blind/diag2/entrants_compare
module load StdEnv/2023 python/3.11 scipy-stack
virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv
source $SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py pyBigWig
case "$1" in ranks) python $O/entrants_ranks.py $O;; tracks) python $O/entrants_tracks.py $O "$2";; qmap) python $O/entrants_qmap.py $O "$2";; esac
