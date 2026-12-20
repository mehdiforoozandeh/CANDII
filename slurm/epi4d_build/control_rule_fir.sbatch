#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_ctrl_rule
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=0:45:00
#SBATCH --gres=none
#SBATCH --requeue
#SBATCH --output=/scratch/mforooz/epi4d_build/converter/logs/ctrl_%A_%a.out
# Frozen control rule (ruling 34) on control pairs built by build_pair.py. env: CODE, LIST (lines: npz json)
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
PY=/scratch/mforooz/epi4d_caonly/venv/bin/python; W=/scratch/mforooz/epi4d_build/converter
read -r NPZ JS < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST")
mkdir -p $W/control
S=$(basename $NPZ .npz)
$PY $CODE/tools/epi4d_build/control_rule.py $NPZ $JS --ref-dir /scratch/mforooz/epi4d_build/ref/qc --out $W/control/$S.json
