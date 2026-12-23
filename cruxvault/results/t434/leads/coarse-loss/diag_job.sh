#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
X=/scratch/mforooz/t434/leads/coarse-loss
set +eu; source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack || exit 3; set -eu
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/v"; source "$SLURM_TMPDIR/v/bin/activate"
pip install -q --no-index h5py
# no argument: the first coarse run. <out name> <arm val folder>: another run
if [ $# -ge 2 ]; then python $X/code/diag_shape.py "$X/$1" "$2"; else python $X/code/diag_shape.py $X/diag_shape.tsv; fi
