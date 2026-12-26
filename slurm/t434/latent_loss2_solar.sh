#!/bin/bash
# t434 latent_loss round 2: pilot trainings of one arm (one process per seed on one GPU), then the
# evalkit score and the pilot score. Exploration only.
#   sbatch -J ll_<tag> -o $E/logs/%x-%j.out latent_loss2_solar.sh <arm> <tag> "<seeds>"
# The arm's config keys come from slurm/t434/latent_loss_arms.json; runs go to runs/<tag>/seed<k>.
# env: WIN training windows (64000); ROOT the data slice (default the pilot slice root_tr);
#      CHROM training chromosome (chr1); DROP config keys to drop (train_halves,heldout_loss);
#      CKROOT the data root named in the checkpoint config when it is not ROOT (eval of older runs);
#      DENOISE=1 also scores the denoising proxy; EVALCHROM extra pilot score on that chromosome.
# Staging: the slice is copied to /dev/shm/mfa76_ll_<job id> and removed by a trap on EXIT. A copy
# left by a killed job of this search is removed by the next job on the node. A requeued job
# restarts an unfinished training from zero (the staged tables carry the job id in their paths).
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:l40s:1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=0-06:00
#SBATCH --requeue
set -uo pipefail
E=/project/compbio-lab/mfa76/explore/latent_loss
D=/project/compbio-lab/mfa76/t434_iter            # read only
KIT=/project/compbio-lab/mfa76/explore/evalkit
ARM=${1:?arm}; TAG=${2:?tag}; SEEDS=${3:?seeds}; WIN=${WIN:-64000}
ROOT=${ROOT:-$D/root_tr}; CHROM=${CHROM:-chr1}; DROP=${DROP-train_halves,heldout_loss}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
EV=$D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json
JID=${SLURM_JOB_ID:-$$}; S=/dev/shm/mfa76_ll_$JID
echo "=== $(hostname) $(date) job $JID arm $ARM tag $TAG seeds $SEEDS win $WIN root $ROOT chrom $CHROM"; nvidia-smi -L || true
trap 'rm -rf $S' EXIT; trap 'exit 143' TERM INT
for d in /dev/shm/mfa76_ll_*; do [ -d "$d" ] || continue; j=${d##*_}
  [ "$j" = "$JID" ] || [ -n "$(squeue -h -j $j -t RUNNING -o %i 2>/dev/null)" ] || rm -rf "$d"; done
T00=$(date +%s); rm -rf $S; mkdir -p $S/pt/tables/eic
cp -rL $ROOT $S/root && cp -rL $D/pt_tr/genome $S/pt/ || { echo "staging failed"; exit 3; }
for f in $D/pt_tr/tables/eic/*; do sed "s#$D/root_tr#$S/root#g" "$f" > $S/pt/tables/eic/$(basename $f); done
echo "=== staged $(date) stage_seconds $(($(date +%s) - T00)) $(du -sh $S | cut -f1)"
R=$S/root/scratch/mforooz; TB=$S/pt/tables/eic
cd $E/code
export PYTHONPATH=$E/code/src:$E/code/tools:$E/code PYTHONUNBUFFERED=1
SET=$($PY -c "import json; a=json.load(open('$E/code/slurm/t434/latent_loss_arms.json'))['$ARM']; a={k:v for k,v in a.items() if not k.startswith('_')}; a.update(chroms=['$CHROM'], windows_seen=$WIN, model_file='$E/code/tools/minicandi/ll_head.py'); print(json.dumps(a))") || exit 2
one() {
  local k=$1 RUN=$E/runs/$TAG/seed$1 OUT=$E/out/ll_${TAG}_s$1 T0=$(date +%s)
  [ -f $RUN/DONE ] || rm -rf $RUN
  export OMP_NUM_THREADS=1
  $PY -m tools.t434.iter_pilot_train --config $E/code/tools/minicandi/configs/t434/holiday/base_trainonly.json \
    --tables $TB --seed $k --out $RUN --remap /scratch/mforooz=$R \
    --drop "$DROP" --set "$SET" --device cuda --workers 9 || return 1
  $PY -c "
import os, torch
p = '$RUN/ckpt.pt'; ck = torch.load(p, map_location='cpu', weights_only=False)
c = {k: (v.replace('$S/root', '$ROOT') if isinstance(v, str) else v) for k, v in ck['config'].items()}
if c != ck['config']:
    ck['config'] = c; torch.save(ck, p + '.tmp'); os.replace(p + '.tmp', p)
" || return 1
  local T1=$(date +%s); echo "=== seed $k trained $(date) train_seconds $((T1 - T0))"
  local EK=$E/ek/${TAG}_s$k.json
  if [ ! -f $EK.done ]; then
    OMP_NUM_THREADS=6 SLURM_CPUS_PER_TASK=6 bash $KIT/score.sh $RUN $EK --name ${TAG}_s$k --code $E/code || return 1
    touch $EK.done; echo "=== seed $k kit scored $(date) kit_seconds $(($(date +%s) - T1))"
  fi
  export OMP_NUM_THREADS=6
  score() { $PY -m tools.t434.iter_pilot --runs $RUN --tables $TB --evalset $EV --out $1 --remap ${CKROOT:-$ROOT}=$S/root \
      --specs "k=1" --windows 200 --region-bins 2048 --coarse 40,200 "${@:2}" && touch $1.done; }
  [ -f $OUT.json.done ] || score $OUT.json --chroms chr21 || return 1
  if [ -n "${DENOISE:-}" ]; then [ -f ${OUT}_denoise.json.done ] || score ${OUT}_denoise.json --chroms chr21 --task denoise || return 1; fi
  if [ -n "${EVALCHROM:-}" ]; then [ -f ${OUT}_$EVALCHROM.json.done ] || score ${OUT}_$EVALCHROM.json --chroms $EVALCHROM || return 1; fi
  echo "=== seed $k done $(date) eval_seconds $(($(date +%s) - T1))"
}
pids=()
for k in $SEEDS; do one $k > $E/logs/${TAG}_s$k.log 2>&1 & pids+=($!); done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
for k in $SEEDS; do grep -h "^===\|Error\|error" $E/logs/${TAG}_s$k.log | tail -6; done
echo "=== job done $(date) rc $rc"; exit $rc
