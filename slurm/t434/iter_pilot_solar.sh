#!/bin/bash
# t434 iter: the pilot comparison on Solar (SFU CS lab node), GPU. Exploration only.
#   sbatch -J t434_i_<name> ... iter_pilot_solar.sh <out.json> <runs csv> "<specs>" <windows> <chroms> [targets-step]
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=0-06:00
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
R=$D/root/scratch/mforooz
OUT=${1:?out}; RUNS=${2:?runs}; SPECS=${3:?specs}; WIN=${4:-96}; CHROMS=${5:-chr1,chr8,chr21}; STEP=${6:-1}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local}"; nvidia-smi -L || true
cd $D/code
export PYTHONPATH=$D/code/src:$D/code/tools:$D/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=8
$PY -m tools.t434.iter_pilot --runs "$RUNS" --tables $D/pt/tables/eic --evalset $R/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json \
  --out "$OUT" --specs "$SPECS" --windows "$WIN" --chroms "$CHROMS" --targets-step "$STEP" \
  --remap "${REMAP-/scratch/mforooz=$R}" --from-frac ${FROM:-0}   # REMAP= (empty) for runs trained on Solar
echo "=== done $(date)"
