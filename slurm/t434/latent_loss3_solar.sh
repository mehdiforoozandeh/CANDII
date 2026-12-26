#!/bin/bash
# t434 latent_loss round 3: the final recipe (tools/minicandi/configs/t434/final_mm_nd_trainonly.json,
# every key kept, whole training genome from the complete dataset copy) with optional extra keys;
# one process per seed on one GPU; then the evalkit score and the pilot score. Exploration only.
#   sbatch -J ll3_<tag> -o $E/logs/%x-%j.out latent_loss3_solar.sh <tag> "<seeds>" '<json of extra keys>'
# Data are read from the project file system (the copy is 234 GB; it is not staged in memory on a
# shared node). Nothing is written to /dev/shm; the EXIT trap removes the job's directory there if
# one exists. A requeued job resumes each training from its checkpoint (train.py) and skips
# finished scores.
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:l40s:1
#SBATCH --cpus-per-task=30
#SBATCH --mem=96G
#SBATCH --time=0-08:00
#SBATCH --requeue
set -uo pipefail
E=/project/compbio-lab/mfa76/explore/latent_loss
D=/project/compbio-lab/mfa76/t434_iter            # read only
KIT=/project/compbio-lab/mfa76/explore/evalkit
TAG=${1:?tag}; SEEDS=${2:?seeds}; SET=${3:-\{\}}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
TB=$D/pt_full/tables/eic; R=$D/root_full/scratch/mforooz
EV=$D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json
JID=${SLURM_JOB_ID:-$$}; S=/dev/shm/mfa76_ll_$JID
trap 'rm -rf $S' EXIT; trap 'exit 143' TERM INT
echo "=== $(hostname) $(date) job $JID tag $TAG seeds $SEEDS set $SET"; nvidia-smi -L || true
echo "=== shm listing on $(hostname): $(ls -d /dev/shm/mfa76_ll* 2>/dev/null | tr '\n' ' ')(end)"
CODE=${CODE:-$E/code}   # code_m: the tree with the masking line merged
cd $CODE
export PYTHONPATH=$CODE/src:$CODE/tools:$CODE PYTHONUNBUFFERED=1
one() {
  local k=$1 RUN=$E/runs3/$TAG/seed$1 OUT=$E/out3/ll_${TAG}_s$1 T0=$(date +%s)
  export OMP_NUM_THREADS=1
  $PY -m tools.t434.iter_pilot_train --config $CODE/tools/minicandi/configs/t434/final_mm_nd_trainonly.json \
    --tables $TB --seed $k --out $RUN --remap /scratch/mforooz=$R --set "$SET" --device cuda --workers 9 || return 1
  local T1=$(date +%s); echo "=== seed $k trained $(date) train_seconds_this_job $((T1 - T0))"
  local EK=$E/ek3/${TAG}_s$k.json
  if [ ! -f $EK.done ]; then
    OMP_NUM_THREADS=6 SLURM_CPUS_PER_TASK=6 bash $KIT/score.sh $RUN $EK --name ${TAG}_s$k --code $CODE || return 1
    touch $EK.done; echo "=== seed $k kit scored $(date) kit_seconds $(($(date +%s) - T1))"
  fi
  export OMP_NUM_THREADS=6
  [ -f $OUT.json.done ] || { $PY -m tools.t434.iter_pilot --runs $RUN --tables $TB --evalset $EV --out $OUT.json \
      --specs "k=1" --windows 200 --region-bins 2048 --coarse 40,200 --chroms chr21 && touch $OUT.json.done; } || return 1
  echo "=== seed $k done $(date) eval_seconds $(($(date +%s) - T1))"
}
mkdir -p $E/runs3 $E/out3 $E/ek3
pids=()
for k in $SEEDS; do one $k >> $E/logs/r3_${TAG}_s$k.log 2>&1 & pids+=($!); done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
for k in $SEEDS; do grep -h "^===\|Error\|error" $E/logs/r3_${TAG}_s$k.log | tail -6; done
echo "=== job done $(date) rc $rc"; exit $rc
