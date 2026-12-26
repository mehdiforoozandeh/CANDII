#!/bin/bash
# t434 evalkit: score one pilot run on the EIC validation targets (fixed chr21 regions). Exploration only.
#   sbatch [-p cs-gpu-research] -J ek_<name> -o $KIT/logs/%x-%j.out $KIT/score.sh <run dir> <out json> [options]
#   (inside an allocation: bash $KIT/score.sh <run dir> <out json> [options])
# options: --code TREE (the code tree that builds the model; default $KIT/code), and every option of
# score.py: --name --adapter module:function --conds full,thin3 --whole-chrom --mode --batch --no-crps
# Rerun-safe: a requeued job continues after the last finished target.
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-02:00
#SBATCH --requeue
set -euo pipefail
KIT=${EVALKIT_HOME:-/project/compbio-lab/mfa76/explore/evalkit}
RUN=${1:?run dir}; OUT=${2:?out json}; shift 2
CODE=$KIT/code; ARGS=()
while [ $# -gt 0 ]; do
  if [ "$1" = "--code" ]; then CODE=$2; shift 2; else ARGS+=("$1"); shift; fi
done
PY=${PY:-/project/compbio-lab/mfa76/envs/t412/bin/python}
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local} run $RUN code $CODE"; nvidia-smi -L || true
cd "$CODE"
export PYTHONPATH=$CODE/src:$CODE/tools:$CODE PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-6} EVALKIT_HOME=$KIT
T0=$(date +%s)
$PY "$KIT/score.py" --run "$RUN" --out "$OUT" "${ARGS[@]}"
echo "=== done $(date) wall_seconds $(($(date +%s) - T0))"
