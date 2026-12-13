#!/bin/bash
#SBATCH --account=def-maxwl --gres=none --cpus-per-task=2 --mem=16G --time=1:00:00
#SBATCH --job-name=eicx_selfdepth_cov --output=/scratch/mforooz/eicx_blind/score_selfdepth_build/%x_%j.out
set -euo pipefail
module load StdEnv/2023 python/3.11 scipy-stack
virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py
B=/scratch/mforooz/eicx_blind
python $B/score_selfdepth_build/selfdepth_cov.py $B/tv_blindavg $B/score_raw/covariates.tsv \
  $B/score_selfdepth_build/covariates_selfdepth.tsv $B/score_selfdepth_build/libsize.tsv
