#!/bin/bash
source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py
set -euo pipefail
cd /scratch/mforooz/t406/sparse_diag/fir/code
A=$1; O=/scratch/mforooz/t406/arm_rmuobs/$A
if [ "$2" = track ]; then python -m tools.t406.decomposition track --index $O/index.tsv --board validation --task-id $SLURM_ARRAY_TASK_ID --out $O
else python -m tools.t406.decomposition collect --index $O/index.tsv --board validation --out $O; fi
