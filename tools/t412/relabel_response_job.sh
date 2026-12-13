#!/bin/bash
# t412 C19: covariate-response test, one checkpoint per array task (tools/t412/relabel_response.py).
# Tasks 0-5: label-only control arm seeds 0-5; tasks 6-11: original_aug seeds 0-5.
#
#   sbatch --array=0-11 tools/t412/relabel_response_job.sh               # full run
#   MAXT=1 sbatch --array=0 --export=ALL -t 00:30:00 tools/t412/relabel_response_job.sh   # smoke
#
# CODE (default code_v6_C19) and OUT (default v6_work/C19/relabel_response) may be overridden.
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 02:00:00
#SBATCH -J t412relresp
#SBATCH -o /project/compbio-lab/mfa76/slurm-logs/t412relresp-%A_%a.out
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=${CODE:-$T/code_v6_C19}
OUT=${OUT:-$T/v6_work/C19/relabel_response}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
D=$T/data
export PYTHONPATH=$CODE/src:$CODE/tools OMP_NUM_THREADS=4
ARMS=(v3_anchored_labelonly__real_aug_syn_f0.1 original_aug)
i=${SLURM_ARRAY_TASK_ID:-0}
ARM=${ARMS[$((i / 6))]}
SEED=$((i % 6))
EXTRA=()
if [ -n "${MAXT:-}" ]; then EXTRA=(--max-targets "$MAXT"); OUT=$OUT/smoke; fi
mkdir -p "$OUT"
echo "code $(cat "$CODE/VERSION") arm $ARM seed $SEED host $(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
$PY "$CODE/tools/t412/relabel_response.py" predict \
  --run "$T/fastloop/runs/$ARM/seed$SEED/run" --arm "$ARM" --seed "$SEED" \
  --eval-tables "$D/tables/eic_v1_3_2_c3" --eval-dir "$D/eval/fastloop" \
  --evalset "$D/eval/fastloop/evalset_c3.json" \
  --features "$D/aux/t412_covstudy_features_xpe.h5" \
  --exclude "$CODE/tools/t412/pefold_exclude.txt" \
  --out "$OUT/${ARM}__seed${SEED}.json" --chrom chr21 --device cuda --workers 7 \
  "${EXTRA[@]}"
