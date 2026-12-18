#!/bin/bash
# t434 xcell-zeroshot: run zs_verify.py in the training kit's environment (kit T434C7).
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
KIT=/project/def-maxwl/mforooz/onion_kit/T434C7
X=/scratch/mforooz/t434/leads/xcell-zeroshot
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
source "$SLURM_TMPDIR/venv_kit/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
python "$X/code/zs_verify.py" "$KIT" "$X/zs/tables_zs0" "$X/zs/zs0.json" C31,C46,C12,C24 "$X/zs/verify_zs0.json"
sha256sum "$X/zs/tables_zs0/measurements.tsv"
