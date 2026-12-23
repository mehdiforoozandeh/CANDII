#!/bin/bash
#SBATCH --job-name=t434_ext_new
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=8
#SBATCH --mem=96000M
#SBATCH --time=04:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/t434/ext80/%x.%j.out
# Extension counts (DNase rule, shift -75, extsize 150) for the new accessibility measurements
# whose read halves live on Nibi only. The rebuild on Fir (12209904) dropped them in stage 2
# because drop_list.py finds no read halves on Fir. The outputs go to Fir's
# measurements_ext_audit by Globus, where the chain finds them gate-passed and keeps the rows.
#   sbatch ext_new_nibi.sh <id list> [ext table, default ext80.tsv]
set -uo pipefail
K=/project/def-maxwl/mforooz/onion_kit/T434C23b
D=/scratch/mforooz/t434/ext80
module load python/3.10.13 scipy-stack
python -m venv --system-site-packages "$SLURM_TMPDIR/venv"; source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q h5py
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
xargs -a "$1" -P 6 -I{} python $K/tools/onion_data/extended_counts.py run --measurement {} \
  --measurements /scratch/mforooz/onion/measurements --ext-table ${2:-$D/ext80.tsv} \
  --work-root /scratch/mforooz --out $D/store
echo "exit $?"
grep -l '"gate_passed": true' $D/store/*/provenance.json | wc -l
