#!/bin/bash
#SBATCH --account=def-maxwl --gres=none --cpus-per-task=2 --mem=32G --time=1:00:00
#SBATCH --job-name=diag2_inputs_trackcheck
#SBATCH --output=/scratch/mforooz/eicx_blind/diag2/inputs_shift/%x_%j.out
module load StdEnv/2023 python/3.11 scipy-stack
virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py
cd /scratch/mforooz/eicx_blind/diag2/inputs_shift
python trackcheck.py /project/def-maxwl/mforooz/ONION/tables/eic_v1_2_blind blind_inputs.tsv \
  /scratch/mforooz/eicx_blind/entry/cov_blind.tsv /scratch/mforooz/eicx_blind/tv_blindavg/counts trackcheck.json
