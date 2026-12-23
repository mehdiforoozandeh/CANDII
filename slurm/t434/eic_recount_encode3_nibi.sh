#!/bin/bash
#SBATCH --job-name=e3nibi
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=6
#SBATCH --mem=48000M
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.out
# D260 recount of the six ENCSR539TKY pooled views on Nibi, where their replicate tagAligns live.
set -uo pipefail
K=/scratch/mforooz/t434/e3kit
module load python/3.10.13 scipy-stack
python -m venv --system-site-packages "$SLURM_TMPDIR/venv"; source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q h5py
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
printf "%s\n" base depth0.125 depth0.25 depth0.50 mapq0 nodedup | xargs -P 6 -I{} python $K/tools/onion_data/extended_counts.py run \
  --measurement ENCSR539TKY.pooled.uniform.{} --measurements /scratch/mforooz/onion/measurements \
  --ext-table $K/ext_encode3.tsv --work-root /scratch/mforooz --out $K/store
echo "exit $?"
