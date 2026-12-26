#!/bin/bash
# t434 latent_loss: pilot trainings of one arm (one process per seed, on one GPU), then the proxy
# score of each. Exploration only. Rerun-safe: a finished training (DONE) and a finished score
# (.done marker) are skipped, so a requeued job continues.
#   sbatch -J ll_<arm> -o $E/logs/%x-%j.out latent_loss_solar.sh <arm> "<seeds>"
# The arm's config keys come from slurm/t434/latent_loss_arms.json (the plain pilot config plus them).
# env: WIN = training windows (default 64000).
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=0-03:00
#SBATCH --requeue
set -uo pipefail
E=/project/compbio-lab/mfa76/explore/latent_loss
D=/project/compbio-lab/mfa76/t434_iter            # read only: the pilot data tree
R=$D/root_tr/scratch/mforooz
ARM=${1:?arm}; SEEDS=${2:?seeds}; WIN=${WIN:-64000}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
KIT=/project/compbio-lab/mfa76/explore/evalkit
EV=$D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local} arm $ARM seeds $SEEDS"; nvidia-smi -L || true
# Staging: the loader workers wait on NFS reads (measured: 0.5 to 0.8 s per step, GPU at 0%). The
# pilot data (3.8 GB of counts, 0.8 GB of genome) are copied once per node to /dev/shm and shared
# by every job of this search on the node; the last job to leave removes the copy.
S=/dev/shm/mfa76_ll; LOCK=/dev/shm/mfa76_ll.lock; JID=${SLURM_JOB_ID:-$$}
prune() { [ -f $S/users ] || return 0; for j in $(cat $S/users); do
  [ "$j" = "$JID" ] || [ -n "$(squeue -h -j $j -t RUNNING -o %i 2>/dev/null)" ] || sed -i "/^$j\$/d" $S/users; done; }
stage() { ( flock 9; mkdir -p $S; prune
  if [ ! -f $S/READY ]; then
    rm -rf $S/root_tr $S/pt; mkdir -p $S/pt/tables/eic
    cp -rL $D/root_tr $S/ && cp -rL $D/pt_tr/genome $S/pt/ || exit 1
    for f in $D/pt_tr/tables/eic/*; do sed "s#$D/root_tr#$S/root_tr#g" "$f" > $S/pt/tables/eic/$(basename $f); done
    touch $S/READY
  fi
  echo $JID >> $S/users ) 9> $LOCK; }
unstage() { ( flock 9; [ -d $S ] || exit 0; sed -i "/^$JID\$/d" $S/users; prune; [ -s $S/users ] || rm -rf $S ) 9> $LOCK; }
trap unstage EXIT; trap 'exit 143' TERM INT
T00=$(date +%s); stage || { echo "staging failed"; exit 3; }
echo "=== staged $(date) stage_seconds $(($(date +%s) - T00)) $(du -sh $S | cut -f1)"
R=$S/root_tr/scratch/mforooz; TB=$S/pt/tables/eic
cd $E/code
export PYTHONPATH=$E/code/src:$E/code/tools:$E/code PYTHONUNBUFFERED=1
SET=$($PY -c "import json; a=json.load(open('$E/code/slurm/t434/latent_loss_arms.json'))['$ARM']; a={k:v for k,v in a.items() if not k.startswith('_')}; a.update(chroms=['chr1'], windows_seen=$WIN, model_file='$E/code/tools/minicandi/ll_head.py'); print(json.dumps(a))") || exit 2
one() {
  local k=$1 RUN=$E/runs/$ARM/seed$1 OUT=$E/out/ll_${ARM}_s$1.json T0=$(date +%s)
  export OMP_NUM_THREADS=1
  $PY -m tools.t434.iter_pilot_train --config $E/code/tools/minicandi/configs/t434/holiday/base_trainonly.json \
    --tables $TB --seed $k --out $RUN --remap /scratch/mforooz=$R \
    --drop train_halves,heldout_loss --set "$SET" --device cuda --workers 9 || return 1
  # the checkpoint's config names the staged paths; rewrite them to the project paths (idempotent)
  $PY -c "
import os, torch
p = '$RUN/ckpt.pt'; ck = torch.load(p, map_location='cpu', weights_only=False)
c = {k: (v.replace('$S/root_tr', '$D/root_tr') if isinstance(v, str) else v) for k, v in ck['config'].items()}
if c != ck['config']:
    ck['config'] = c; torch.save(ck, p + '.tmp'); os.replace(p + '.tmp', p)
" || return 1
  local T1=$(date +%s); echo "=== seed $k trained $(date) train_seconds $((T1 - T0))"
  # the shared ruler (explore/evalkit): challenge measures, NLL and CRPS, full and thinned inputs
  local EK=$E/ek/${ARM}_s$k.json
  if [ ! -f $EK.done ]; then
    OMP_NUM_THREADS=6 SLURM_CPUS_PER_TASK=6 bash $KIT/score.sh $RUN $EK --name ${ARM}_s$k --code $E/code || return 1
    touch $EK.done; echo "=== seed $k kit scored $(date) kit_seconds $(($(date +%s) - T1))"
  fi
  [ -f $OUT.done ] && { echo "=== seed $k score exists"; return 0; }
  export OMP_NUM_THREADS=6
  $PY -m tools.t434.iter_pilot --runs $RUN --tables $TB --evalset $EV --out $OUT \
    --remap $D/root_tr=$S/root_tr --specs "k=1" --windows 200 --region-bins 2048 --chroms chr21 --coarse 40,200 || return 1
  touch $OUT.done; echo "=== seed $k done $(date) eval_seconds $(($(date +%s) - T1))"
}
pids=()
for k in $SEEDS; do one $k > $E/logs/${ARM}_s$k.log 2>&1 & pids+=($!); done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
for k in $SEEDS; do grep -h "^===\|windows_seen\|Error\|error" $E/logs/${ARM}_s$k.log | tail -6; done
echo "=== job done $(date) rc $rc"; exit $rc
