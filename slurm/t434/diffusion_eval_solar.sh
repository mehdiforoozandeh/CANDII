#!/bin/bash
# t434 diffusion: eval only of existing pilot runs (any folder; read only). Exploration only.
#   sbatch -J t434_df_E_<name> -o $E/logs/%x-%j.out diffusion_eval_solar.sh <out.json> <runs csv> "<specs>" [task]
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-04:00
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
E=/project/compbio-lab/mfa76/explore/diffusion
OUT=${1:?out}; RUNS=${2:?runs}; SPECS=${3:?specs}; TASK=${4:-impute}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local}"; nvidia-smi -L || true
cd $E/code
export PYTHONPATH=$E/code/src:$E/code/tools:$E/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=6
T0=$(date +%s)
$PY -m tools.t434.iter_pilot --runs "$RUNS" --tables $D/pt_tr/tables/eic --evalset $D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json \
  --out "$OUT" --specs "$SPECS" --windows ${EVALWIN:-96} --chroms chr21 --task $TASK
echo "=== done $(date) eval_seconds $(($(date +%s) - T0))"
