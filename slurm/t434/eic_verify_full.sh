#!/bin/bash
#SBATCH --job-name=eicfull
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=2
#SBATCH --mem=8000M
#SBATCH --time=01:00:00
#SBATCH --output=%x.%A_%a.out
# The full reproduction pass: every track of the challenge's list, chr1+chr8+chr21, one
# round-robin shard per array task. Args: <code dir> <out dir> <tables> <synapse> <measurements>
# <tag> [extra eic_verify args, e.g. --experiments FILE for a rerun on a list]. Shard count =
# the array size. Merge: the pilot.<tag>.<i>.tsv files share one header.
exec 2>&1
set -euo pipefail
CODE=$1; OUT=$2; TABLES=$3; SYN=$4; MEAS=$5; TAG=$6; shift 6
N=${SLURM_ARRAY_TASK_COUNT:-1}; I=${SLURM_ARRAY_TASK_ID:-0}
module load python/3.10.13 scipy-stack
python -m venv --system-site-packages "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q h5py
cd "$CODE"
python eic_verify.py pilot --tables "$TABLES" --synapse "$SYN" --measurements "$MEAS" \
    --chrom chr1,chr8,chr21 --depth-check --blacklist "$CODE/hg38.blacklist.bed.gz" \
    --named "$CODE/eic_published_accessions.tsv" --shard "$I/$N" \
    --tag "$TAG.$I" --out "$OUT" "$@"
