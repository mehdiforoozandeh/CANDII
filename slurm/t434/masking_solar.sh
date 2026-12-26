#!/bin/bash
# t434 masking: one pilot training on Solar (chr1), then its proxy scores on chr21: imputation with
# all inputs, imputation with thinned inputs (--max-inputs 3), denoising. Exploration only.
# Rerun-safe (the shared partition can requeue): a finished training (DONE) and a complete score
# file are skipped; an interrupted training resumes from its checkpoint.
#   sbatch -J t434_m_<arm>_s<k> -o $E/logs/%x-%j.out masking_solar.sh <arm> <seed> '<--set JSON members>' [windows]
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-03:00
#SBATCH --requeue
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
E=/project/compbio-lab/mfa76/explore/masking
R=$D/root_tr/scratch/mforooz
ARM=${1:?arm}; SEED=${2:?seed}; EXTRA=${3:-}; WIN=${4:-64000}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
# arms named crps* run from code_crps/: this tree plus tools/minicandi/losses.py of
# origin/exp/t434-latent-loss (the key loss_crps_weight of the sister loss line)
CODE=$E/code; case "$ARM" in crps*) CODE=$E/code_crps;; esac
RUN=${RUNDIR:-$E/runs/$ARM/seed$SEED}
TAB=$D/pt_tr/tables/eic
EV=$D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json
SET="\"chroms\": [\"chr1\"], \"windows_seen\": $WIN"
[ -z "$EXTRA" ] || SET="$SET, $EXTRA"
# local copy of the chr1 training files (3.8 GB): the network file system was the slowest step
# (0.41 s a step against 0.13 on the lab node). Same bytes, so the batch stream does not change.
TRTAB=$TAB
if [ -d /localscratch ] && [ -n "${SLURM_JOB_ID:-}" ] && [ -z "${NOSTAGE:-}" ] && [ ! -f $RUN/DONE ]; then
  L=/localscratch/$USER/t434m_${SLURM_JOB_ID}
  if [ ! -f $L/READY ]; then
    ts=$(date +%s); mkdir -p $L/tables/eic
    # round 2: the copy with chr1, chr8, chr21 and the halves ($E/root_h; chr1 counts are the same bytes)
    rsync -a ${STAGESRC:-$E/root_h}/ $L/root_tr/
    rsync -aL $D/pt_tr/genome/ $L/genome/
    for f in $TAB/*; do sed "s#$D/root_tr#$L/root_tr#g" $f > $L/tables/eic/$(basename $f); done
    touch $L/READY; echo "=== staged to $L seconds $(($(date +%s) - ts))"
  fi
  TRTAB=$L/tables/eic; R=$L/root_tr/scratch/mforooz
fi
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local} arm $ARM seed $SEED -> $RUN"; nvidia-smi -L || true
cd $CODE
export PYTHONPATH=$CODE/src:$CODE/tools:$CODE PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
T0=$(date +%s)
if [ ! -f $RUN/DONE ]; then
  $PY -m tools.t434.iter_pilot_train --config $CODE/tools/minicandi/configs/t434/holiday/base_trainonly.json --tables $TRTAB \
    --seed $SEED --out $RUN --remap /scratch/mforooz=$R --drop "train_halves,heldout_loss" \
    --set "{$SET}" --device cuda --workers 9
fi
T1=$(date +%s); echo "=== trained $(date) train_seconds $((T1 - T0))"
export OMP_NUM_THREADS=6
score () {   # name, extra args
  local out=$E/out/${ARM}_s${SEED}_$1.json
  if [ -f $out ] && $PY -c "import json,sys; sys.exit(0 if len(json.load(open('$out'))['rows']) >= 45 else 1)"; then
    echo "=== $1 already scored"; return 0; fi
  local t=$(date +%s)
  # a checkpoint trained from the local copy holds its paths; that copy is removed with the job
  local old=$(grep -o '/localscratch/[^"]*/root_tr' $RUN/pilot_config.json | head -1) rm=""
  [ -z "$old" ] || [ -d "$old" ] || rm="--remap $old=$D/root_tr"
  $PY -m tools.t434.iter_pilot $rm --runs $RUN --tables $TAB --evalset $EV --out $out --specs "k=1" \
    --windows ${EVALWIN:-96} --chroms chr21 ${@:2}
  echo "=== scored $1 seconds $(($(date +%s) - t))"
}
# the shared scoring kit: challenge measures, NLL and CRPS under full and thinned (thin3) inputs
KIT=/project/compbio-lab/mfa76/explore/evalkit
mkdir -p $E/out/kit
if [ ! -f $E/out/kit/${ARM}_s${SEED}.done ]; then
  t=$(date +%s)
  bash $KIT/score.sh $RUN $E/out/kit/${ARM}_s${SEED}.json --name ${ARM}_s${SEED} --code $CODE
  touch $E/out/kit/${ARM}_s${SEED}.done; echo "=== scored kit seconds $(($(date +%s) - t))"
fi
cd $CODE
export PYTHONPATH=$CODE/src:$CODE/tools:$CODE PYTHONUNBUFFERED=1 OMP_NUM_THREADS=6
score denoise --task denoise
score full       # round 2: the coverage of the predictive intervals (cov90, cov50, pit) is in this file
if [ -n "${OLDSCORES:-}" ]; then score full; score thin --max-inputs 3; fi
touch $E/out/${ARM}_s${SEED}.ok
echo "=== done $(date) eval_seconds $(($(date +%s) - T1))"
