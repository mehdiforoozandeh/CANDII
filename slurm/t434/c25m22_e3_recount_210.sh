#!/bin/bash
#SBATCH --job-name=t434_c25m22_e3rep1_210
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=6
#SBATCH --mem=48000M
#SBATCH --time=01:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/t434/e3kit/%x.%j.out
# D263 at 210 bp (replicate 1 own ENCODE3 value, coordinator 2026-12-21) + D260: recount the six ENCSR539TKY pooled views at the ENCODE3 length from the
# replicate-1 read set the head uses (measurements_t403, copied back into measurements/ on
# 2026-12-21). The earlier D260 recount (Nibi 30887690) read the two-replicate rebuild, which
# D263 reversed. Its tagAligns live on Nibi only (/scratch/mforooz/t403/rebuild/work). Output
# goes to a fresh store, store_rep1, and is copied to Fir's measurements_ext_e3 by Globus.
set -uo pipefail
K=/scratch/mforooz/t434/e3kit
module load python/3.10.13 scipy-stack
python -m venv --system-site-packages "$SLURM_TMPDIR/venv"; source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q h5py
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
printf "%s\n" base depth0.125 depth0.25 depth0.50 mapq0 nodedup | xargs -P 6 -I{} python $K/tools/onion_data/extended_counts.py run \
  --measurement ENCSR539TKY.pooled.uniform.{} --measurements /scratch/mforooz/onion/measurements \
  --ext-table $K/ext_encode3.d263.tsv --work-root /scratch/mforooz --out $K/store_rep1_210
echo "exit $?"
