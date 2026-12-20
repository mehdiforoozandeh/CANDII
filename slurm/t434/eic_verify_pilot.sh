#!/bin/bash
#SBATCH --job-name=eicverify
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=2
#SBATCH --mem=8000M
#SBATCH --time=01:30:00
#SBATCH --output=%x.%j.out
# The EIC reproduction pilot: tools/t434/eic_verify.py on one cluster. Args: <code dir> <out dir>
# <tables> <synapse> <measurements> <tag> <track list> [extra eic_verify args...]
exec 2>&1
set -euo pipefail
CODE=$1; OUT=$2; TABLES=$3; SYN=$4; MEAS=$5; TAG=$6; TRACKS=$7; shift 7
module load python/3.10.13 scipy-stack
python -m venv --system-site-packages "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q h5py
cd "$CODE"
TIME=""; [ -x /usr/bin/time ] && TIME="/usr/bin/time -v"
$TIME python eic_verify.py pilot --tables "$TABLES" --synapse "$SYN" --measurements "$MEAS" \
    --tracks "$TRACKS" --chrom chr21 --depth-check --blacklist "$CODE/hg38.blacklist.bed.gz" \
    --tag "$TAG" --out "$OUT" "$@"
