#!/bin/bash
# t403: run tools/onion_data/patch_average.py in the kit environment (h5py, torch).
#   sbatch <kit>/slurm/t403/average.sh <kit> --reference ... --tables ... --tracks ... (--out ... | --check)
#SBATCH --account=def-maxwl
#SBATCH --job-name=t403_avg
#SBATCH --output=/project/def-maxwl/mforooz/ONION/logs/t403_avg_%j.out
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=32000M
#SBATCH --gres=none
set -euo pipefail
KIT="${1:?kit}"; shift
cat "$KIT/.kit_stamp" 2>/dev/null || true
set +u; module load python/3.10.13; set -u
virtualenv --no-download "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
source "$KIT/slurm/_kit_pin.sh"
python "$KIT/tools/onion_data/patch_average.py" "$@"
echo "[t403-avg] exit=$?"
