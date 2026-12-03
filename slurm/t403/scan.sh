#!/bin/bash
# t403 step 4: per-chromosome depth balance of every row of the Nibi overlap store.
# Submit (login node; <kit> holds tools/onion_data/chrom_balance.py):
#   ls /scratch/mforooz/onion/measurements > $OUT/rows.txt; split -n l/8 -d rows.txt $OUT/rows.
#   sbatch --array=0-7 <kit>/slurm/t403/scan.sh <kit> $OUT [measurements dir]
# The measurements dir defaults to the overlap store; the t403 rebuild passes its own root.
# Writes $OUT/scan.<i>.tsv and $OUT/per_chrom.<i>.tsv (2 files per shard).
#SBATCH --account=def-maxwl
#SBATCH --job-name=t403_scan
#SBATCH --output=/project/def-maxwl/mforooz/ONION/logs/t403_scan_%A_%a.out
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000M
#SBATCH --gres=none
set -euo pipefail
KIT="${1:?kit}"; OUT="${2:?out dir}"; MEAS="${3:-/scratch/mforooz/onion/measurements}"
I=$(printf '%02d' "${SLURM_ARRAY_TASK_ID:?array task}")
module load python/3.11.5
virtualenv -q --no-download "$SLURM_TMPDIR/v"; source "$SLURM_TMPDIR/v/bin/activate"
pip install -q --no-index h5py numpy
python "$KIT/tools/onion_data/chrom_balance.py" scan --measurements "$MEAS" \
  --rows "$OUT/rows.$I" --out "$OUT/scan.$I.tsv" --per-chrom "$OUT/per_chrom.$I.tsv"
