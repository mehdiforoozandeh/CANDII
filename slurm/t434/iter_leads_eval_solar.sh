#!/bin/bash
# t434 iter-leads: eval only, of existing pilot runs (coarse scale; the denoising task). Exploration only.
#   sbatch -J t434_i_LE_<name> -o $D/logs/%x-%j.out iter_leads_eval_solar.sh <out.json> <runs csv> "<specs>" <task> [from-frac]
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-03:00
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
OUT=${1:?out}; RUNS=${2:?runs}; SPECS=${3:?specs}; TASK=${4:-impute}; FROM=${5:-0}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local}"; nvidia-smi -L || true
cd $D/code_leads
export PYTHONPATH=$D/code_leads/src:$D/code_leads/tools:$D/code_leads PYTHONUNBUFFERED=1 OMP_NUM_THREADS=6
T0=$(date +%s)
$PY -m tools.t434.iter_pilot --runs "$RUNS" --tables $D/${PT:-pt}/tables/eic --evalset $D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json \
  --out "$OUT" --specs "$SPECS" --windows ${WIN:-96} --chroms chr21 --from-frac $FROM --coarse 40,200 --task $TASK --region-bins ${REGION:-0}
echo "=== done $(date) eval_seconds $(($(date +%s) - T0))"
