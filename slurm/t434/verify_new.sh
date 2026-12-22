#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=t434_verify_new
#SBATCH --cpus-per-task=4
#SBATCH --mem=32000M
#SBATCH --time=3:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/t434_fetch/verify_new_%j.out
# t434: verify ONLY the measurements a fetched-route build just made. build_row.sh's verify
# recounts every measurement of the experiment, and the single-end ablation arm (`se`) of these
# experiments was built elsewhere: its read set was never on Nibi, so that verify always fails
# with FileNotFoundError on pooled.uniform/se/pr1.tagAlign.gz. Usage:
#   sbatch verify_new.sh <experiment> <unit.layer.arm> [...]
set -uo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T434C23b; OUT=/scratch/mforooz/onion/measurements
EXP=$1; shift
set +u; module load apptainer/1.3.5 python/3.10.13; set -u
virtualenv --no-download "$SLURM_TMPDIR/kitvenv" && source "$SLURM_TMPDIR/kitvenv/bin/activate" &&
  pip install -q --no-index --upgrade pip && pip install -q --no-index -r "$KIT/requirements-fir.txt" &&
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt" &&
  pip install -q --no-index pyBigWig || exit 4
cd "$KIT" && source "$KIT/slurm/_kit_pin.sh"
V=$SLURM_TMPDIR/verify_set; mkdir -p "$V"
for m in "$@"; do ln -s "$OUT/$EXP.$m" "$V/$EXP.$m"; done
python tools/onion_data/align_views.py verify --measurements "$V" --experiment "$EXP"
rc=$?; echo "=== verify $EXP ($*) exit=$rc"; exit "$rc"
