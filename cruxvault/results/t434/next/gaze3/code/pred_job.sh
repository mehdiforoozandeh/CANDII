#!/bin/bash
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-08:00
#SBATCH -J gaze3_pred
#SBATCH -o /project/compbio-lab/mfa76/gaze3/logs/pred-%j.log
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
G=/project/compbio-lab/mfa76/gaze3
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
cd $D/code
export PYTHONPATH=$G/code:$D/code/src:$D/code/tools:$D/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=5
echo "=== $(hostname) $(date) job $SLURM_JOB_ID"; nvidia-smi -L || true
$PY $G/code/pred_dump.py --runs $D/runs/c1_base/seed0,$D/runs/c1_base/seed1 --tables $D/pt_full/tables/eic --remap $D/root_tr=/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34/root \
  --evalset $D/pt_full/eval/eic/evalset.json --out $G/pred --windows ${WIN:-700}
echo "=== done $(date)"
