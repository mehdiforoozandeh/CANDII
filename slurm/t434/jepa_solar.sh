#!/bin/bash
# t434 jepa: a chr1 pilot training on Solar from explore/jepa/code, then its proxy score. Exploration only.
#   sbatch -J jepa_<arm>_s<k> -o $J/logs/%x-%j.out jepa_solar.sh <config under configs/t434> <seed> <tag> <windows> ['<--set JSON members>']
# env: PREWIN = windows of a JEPA-only first phase (run pre_<tag>, jepa_only true, PRESET = its extra
# members); the main run then starts from it (init_from). ALSO = '<tag2>|<members2>': a second main run
# from the same first phase. Rerun-safe: train.py resumes or skips; a finished score file is kept.
#SBATCH -A compbio-lab
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-03:00
#SBATCH --requeue
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter            # read only: data, tables, evaluation set
J=/project/compbio-lab/mfa76/explore/jepa
R=$D/root_tr/scratch/mforooz
CFG=${1:?config}; SEED=${2:?seed}; TAG=${3:?tag}; WIN=${4:?windows}; EXTRA=${5:-}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
TAB=$D/pt_tr/tables/eic
EV=$D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local} $CFG seed $SEED tag $TAG"; nvidia-smi -L || true
cd $J/code
export PYTHONPATH=$J/code/src:$J/code/tools:$J/code PYTHONUNBUFFERED=1

train() {   # <tag> <windows> <members>
  local run=$J/runs/$1/seed$SEED set="\"chroms\": [\"chr1\"], \"windows_seen\": $2"
  [ -z "$3" ] || set="$set, $3"
  local t0=$(date +%s)
  OMP_NUM_THREADS=1 $PY -m tools.t434.iter_pilot_train --config $J/code/tools/minicandi/configs/t434/$CFG --tables $TAB \
    --seed $SEED --out $run --remap /scratch/mforooz=$R --drop train_halves,heldout_loss \
    --set "{$set}" --device cuda --workers 9
  echo "=== trained $1 $(date) train_seconds $(($(date +%s) - t0))"
}
score() {   # <tag>
  local out=$J/out/$1_s$SEED.json t0=$(date +%s)
  if [ -f $out.done ]; then echo "=== score kept $out"; return; fi
  OMP_NUM_THREADS=6 $PY -m tools.t434.iter_pilot --runs $J/runs/$1/seed$SEED --tables $TAB --evalset $EV --out $out \
    --specs "k=1" --windows 200 --chroms chr21 --coarse 40,200 --region-bins 2048
  touch $out.done
  echo "=== scored $1 $(date) eval_seconds $(($(date +%s) - t0))"
}
if [ -n "${PREWIN:-}" ]; then
  train pre_$TAG $PREWIN "\"jepa_only\": true${PRESET:+, $PRESET}"
  INIT="\"init_from\": \"$J/runs/pre_$TAG/seed$SEED/ckpt.pt\""
  train $TAG $WIN "$INIT${EXTRA:+, $EXTRA}"; score $TAG
  if [ -n "${ALSO:-}" ]; then
    train ${ALSO%%|*} $WIN "$INIT, ${ALSO#*|}"; score ${ALSO%%|*}
  fi
else
  train $TAG $WIN "$EXTRA"; score $TAG
fi
echo "=== done $(date)"
