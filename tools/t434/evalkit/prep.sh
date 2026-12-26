#!/bin/bash
# t434 evalkit: the one-time cache and reference entries (CPU).  sbatch -J ek_prep -o $KIT/logs/%x-%j.out prep.sh <steps...>
#SBATCH -A compbio-lab
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-03:00
#SBATCH --requeue
set -euo pipefail
KIT=${EVALKIT_HOME:-/project/compbio-lab/mfa76/explore/evalkit}
CODE=$KIT/code
PY=${PY:-/project/compbio-lab/mfa76/envs/t412/bin/python}
cd "$CODE"
export PYTHONPATH=$CODE/src:$CODE/tools:$CODE PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 EVALKIT_HOME=$KIT
for step in "$@"; do
  echo "=== $step $(date)"
  case $step in
    base) [ -s $KIT/cache/truth_chr21.npz ] || $PY "$KIT/prep.py" base ;;
    average) [ -s $KIT/cache/avg_train_chr21.npz ] || $PY "$KIT/prep.py" average ;;
    refs) $PY "$KIT/prep.py" refs ;;
  esac
done
echo "=== done $(date)"
