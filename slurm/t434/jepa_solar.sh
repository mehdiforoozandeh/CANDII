#!/bin/bash
# t434 jepa: a chr1 pilot training on Solar from explore/jepa/code, then its proxy score. Exploration only.
#   sbatch -J jepa_<arm>_s<k> -o $J/logs/%x-%j.out jepa_solar.sh <config under configs/t434> <seed> <tag> <windows> ['<--set JSON members>']
#   score only: jepa_solar.sh score 0 <out name> <run dir> [--thin3]
#   kit only: jepa_solar.sh kit 0 "<arm>:<seed> ..." 0
# env: HOLDKEYS = cell:assay,... left out of training (iter_pilot_train --holdout-keys); EVALSET = another
# evaluation set for the pilot scorer. PREONLY=1 stops after the JEPA-only first phase (the collapse screen). PREWIN = windows of a JEPA-only first phase (run pre_<tag>, jepa_only true, PRESET = its extra
# members); the main run then starts from it (init_from). ALSO = '<tag2>|<members2>': a second main run
# from the same first phase. Each main run is scored by iter_pilot.py and by the shared kit. Rerun-safe: train.py resumes or skips; a finished score file is kept.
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
KIT=/project/compbio-lab/mfa76/explore/evalkit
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
    --set "{$set}" --device cuda --workers 9 --holdout-keys "${HOLDKEYS:-}"
  echo "=== trained $1 $(date) train_seconds $(($(date +%s) - t0))"
}
score1() {  # <run dir> <out json> [--thin3]
  local t0=$(date +%s)
  if [ -f $2.done ]; then echo "=== score kept $2"; return; fi
  OMP_NUM_THREADS=6 $PY -m tools.t434.iter_pilot --runs $1 --tables $TAB --evalset ${EVALSET:-$EV} --out $2 \
    --specs "k=1" --windows 200 --chroms chr21 --coarse 40,200 --region-bins 2048 ${3:-}
  touch $2.done
  echo "=== scored $2 $(date) eval_seconds $(($(date +%s) - t0))"
}
score() {   # <tag>: the pilot scorer (block sums), full inputs; THIN3=1 adds thinned inputs
  score1 $J/runs/$1/seed$SEED $J/out/$1_s$SEED.json
  [ -z "${THIN3:-}" ] || score1 $J/runs/$1/seed$SEED $J/out/thin3_$1_s$SEED.json --thin3
}
kit() {     # <tag>: the shared scoring kit (challenge measures, full and thinned inputs); KITSCORE=1
  [ -n "${KITSCORE:-}" ] || return 0
  local out=$J/out/ek_$1_s$SEED.json
  if [ -f $out.done ]; then echo "=== kit score kept $out"; return; fi
  bash $KIT/score.sh $J/runs/$1/seed$SEED $out --code $J/code --name $1_s$SEED && touch $out.done
}
if [ "$CFG" = "score" ]; then      # score only: <tag> = name, <windows> = run dir, 5th = --thin3 or empty
  score1 $WIN $J/out/$TAG.json $EXTRA
elif [ "$CFG" = "kit" ]; then      # kit only: <tag> = "arm:seed arm:seed ..." (quoted)
  for x in $TAG; do SEED=${x#*:}; KITSCORE=1 kit ${x%%:*}; done
elif [ -n "${PREWIN:-}" ]; then
  train pre_$TAG $PREWIN "\"jepa_only\": true${PRESET:+, $PRESET}"
  if [ -n "${PREONLY:-}" ]; then echo "=== done (first phase only) $(date)"; exit 0; fi
  INIT="\"init_from\": \"$J/runs/pre_$TAG/seed$SEED/ckpt.pt\""
  train $TAG $WIN "$INIT${EXTRA:+, $EXTRA}"; kit $TAG; score $TAG
  if [ -n "${ALSO:-}" ]; then
    train ${ALSO%%|*} $WIN "$INIT, ${ALSO#*|}"; kit ${ALSO%%|*}; score ${ALSO%%|*}
  fi
else
  train $TAG $WIN "$EXTRA"; kit $TAG; score $TAG
fi
echo "=== done $(date)"
