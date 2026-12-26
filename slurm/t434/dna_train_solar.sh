#!/bin/bash
# t434 dna-encoder investigation: pilot trainings of one arm (one process per seed on one GPU), then
# the evalkit score of each seed. Exploration only. Adapted from slurm/t434/latent_loss2_solar.sh.
#   SET='{"dna": "off"}' sbatch -J dn_<tag> -o $E/logs/%x-%j.out dna_train_solar.sh <tag> "<seeds>"
# env: SET   JSON of config keys that replace those of the plain pilot config (default {})
#      WIN   training windows (64000);  CHROMS training chromosomes, comma list (chr1)
#      ROOT  the data slice (default the pilot slice t434_iter/root_tr: chr1 and chr21)
#      PROBE=1 also runs tools/t434/dna_probe.py on each seed (DNA perturbations at inference)
# Staging: the slice is copied to /dev/shm/mfa76_dn_<job id> and removed by a trap on EXIT. A copy
# left by a killed job of this line is removed by the next job of this line on the node.
# Rerun-safe: a finished seed (runs/<tag>/seed<k>/DONE, ek/<tag>_s<k>.json.done) is skipped.
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:l40s:1
#SBATCH --cpus-per-task=30
#SBATCH --mem=96G
#SBATCH --time=0-08:00
#SBATCH --requeue
set -uo pipefail
E=/project/compbio-lab/mfa76/explore/dna
D=/project/compbio-lab/mfa76/t434_iter            # read only
KIT=/project/compbio-lab/mfa76/explore/evalkit    # read only
TAG=${1:?tag}; SEEDS=${2:?seeds}; WIN=${WIN:-64000}; SET=${SET:-{\}}
ROOT=${ROOT:-$D/root_tr}; CHROMS=${CHROMS:-chr1}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
JID=${SLURM_JOB_ID:-$$}; S=/dev/shm/mfa76_dn_$JID
echo "=== $(hostname) $(date) job $JID tag $TAG seeds $SEEDS win $WIN root $ROOT chroms $CHROMS set $SET"; nvidia-smi -L || true
trap 'rm -rf $S' EXIT; trap 'exit 143' TERM INT
for d in /dev/shm/mfa76_dn_*; do [ -d "$d" ] || continue; j=${d##*_}
  [ "$j" = "$JID" ] || [ -n "$(squeue -h -j $j -t RUNNING -o %i 2>/dev/null)" ] || rm -rf "$d"; done
T00=$(date +%s); rm -rf $S; mkdir -p $S/pt/tables/eic
cp -rL $ROOT $S/root && cp -rL $D/pt_tr/genome $S/pt/ || { echo "staging failed"; exit 3; }
for f in $D/pt_tr/tables/eic/*; do sed "s#$D/root_tr#$S/root#g" "$f" > $S/pt/tables/eic/$(basename $f); done
echo "=== staged $(date) stage_seconds $(($(date +%s) - T00)) $(du -sh $S | cut -f1)"
R=$S/root/scratch/mforooz; TB=$S/pt/tables/eic
cd $E/code
export PYTHONPATH=$E/code/src:$E/code/tools:$E/code PYTHONUNBUFFERED=1
NS=$(echo $SEEDS | wc -w); WK=$(( (${SLURM_CPUS_PER_TASK:-12} - NS) / NS )); [ $WK -gt 9 ] && WK=9
FULLSET=$($PY -c "
import json, sys
a = json.loads(sys.argv[1]); a.update(chroms=sys.argv[2].split(','), windows_seen=int(sys.argv[3]))
for k, v in list(a.items()):
    if isinstance(v, str) and v.startswith('@E/'):
        a[k] = '$E/' + v[3:]
print(json.dumps(a))" "$SET" "$CHROMS" "$WIN") || exit 2
one() {
  local k=$1 RUN=$E/runs/$TAG/seed$1 T0=$(date +%s)
  if [ ! -f $RUN/DONE ]; then
    rm -rf $RUN
    OMP_NUM_THREADS=1 $PY -m tools.t434.iter_pilot_train --config $E/code/tools/minicandi/configs/t434/holiday/base_trainonly.json \
      --tables $TB --seed $k --out $RUN --remap /scratch/mforooz=$R \
      --drop "train_halves,heldout_loss" --set "$FULLSET" --device cuda --workers $WK || return 1
    $PY -c "
import os, torch
p = '$RUN/ckpt.pt'; ck = torch.load(p, map_location='cpu', weights_only=False)
c = {k: (v.replace('$S/root', '$ROOT') if isinstance(v, str) else v) for k, v in ck['config'].items()}
if c != ck['config']:
    ck['config'] = c; torch.save(ck, p + '.tmp'); os.replace(p + '.tmp', p)
" || return 1
  fi
  local T1=$(date +%s); echo "=== seed $k trained $(date) train_seconds $((T1 - T0))"
  local EK=$E/ek/${TAG}_s$k.json
  if [ ! -f $EK.done ]; then
    OMP_NUM_THREADS=2 SLURM_CPUS_PER_TASK=$((WK + 1)) bash $KIT/score.sh $RUN $EK --name ${TAG}_s$k --code $E/code \
      --workers $((WK > 7 ? 7 : WK)) --crps-workers 2 || return 1
    touch $EK.done; echo "=== seed $k kit scored $(date) kit_seconds $(($(date +%s) - T1))"
  fi
  if [ -n "${PROBE:-}" ] && [ ! -f $E/probe/${TAG}_s$k.json.done ]; then
    OMP_NUM_THREADS=4 $PY -m tools.t434.dna_probe --run $RUN --out $E/probe/${TAG}_s$k.json && touch $E/probe/${TAG}_s$k.json.done
  fi
  echo "=== seed $k done $(date) total_seconds $(($(date +%s) - T0))"
}
mkdir -p $E/logs $E/ek $E/probe $E/runs
pids=()
for k in $SEEDS; do one $k > $E/logs/${TAG}_s$k.log 2>&1 & pids+=($!); done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
for k in $SEEDS; do grep -h "^===\|Error\|error" $E/logs/${TAG}_s$k.log | tail -6; done
echo "=== job done $(date) rc $rc"; exit $rc
