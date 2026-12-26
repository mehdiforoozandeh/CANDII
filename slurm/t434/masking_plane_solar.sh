#!/bin/bash
# t434 masking round 2: one lane that runs PAR items at a time on one GPU (the 1 M-parameter model
# uses 0.5 GB of GPU memory; the loader's CPU time is the limit). Each of the PAR workers takes
# items from the shared list as masking_lane_solar.sh does; a claim holds <job id>.<worker>.
#   QUEUE=<list> PAR=3 [BODY=masking_eval_solar.sh] sbatch --export=ALL -p cs-gpu-research \
#     --gres=gpu:rtx_a5000:1 --cpus-per-task=24 -J t434_m_plane<k> -o $E/logs/%x-%j.out masking_plane_solar.sh
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:rtx_a5000:1
#SBATCH --cpus-per-task=24
#SBATCH --mem=80G
#SBATCH --time=0-08:00
#SBATCH --requeue
set -uo pipefail
E=/project/compbio-lab/mfa76/explore/masking
JOB=${SLURM_JOB_ID:?}
START=$(date +%s)
mkdir -p $E/claims $E/failed
trap 'rm -rf /localscratch/$USER/t434m_$JOB' EXIT TERM
worker () {
  local ME=$JOB.$1 ARM SEED EXTRA PICK C OWNER
  # the first worker stages the data; the others wait for it (training body only)
  if [ "$1" != 1 ] && [ -z "${BODY:-}" ]; then
    for _ in $(seq 120); do [ -f /localscratch/$USER/t434m_$JOB/READY ] && break; sleep 5; done
  fi
  while [ $(( $(date +%s) - START )) -lt 25200 ]; do
    PICK=""
    while IFS=$'\t' read -r ARM SEED EXTRA; do
      [ -n "$ARM" ] || continue
      [ -f $E/out/${ARM}_s${SEED}.ok ] && continue
      [ -f $E/failed/${ARM}_s${SEED} ] && continue
      C=$E/claims/${ARM}_s${SEED}
      if mkdir $C 2>/dev/null; then echo $ME > $C/job; PICK=1; break; fi
      OWNER=$(cat $C/job 2>/dev/null || echo none)
      if [ "$OWNER" = "$ME" ]; then PICK=1; break; fi
      if [ "$OWNER" != none ] && [ -z "$(squeue -h -j ${OWNER%%.*} 2>/dev/null)" ]; then echo $ME > $C/job; PICK=1; break; fi
    done < ${QUEUE:-$E/queue.tsv}
    [ -n "$PICK" ] || { echo "=== worker $ME: no item left $(date)"; break; }
    echo "=== worker $ME takes $ARM seed $SEED [$EXTRA] $(date)"
    bash $E/code/slurm/t434/${BODY:-masking_solar.sh} "$ARM" "$SEED" "$EXTRA" > $E/logs/item_${ARM}_s${SEED}.$JOB.out 2>&1 \
      || echo "=== worker $ME: FAILED $ARM seed $SEED"
    [ -f $E/out/${ARM}_s${SEED}.ok ] || touch $E/failed/${ARM}_s${SEED}
    echo "=== worker $ME ends $ARM seed $SEED $(date)"
  done
}
for i in $(seq ${PAR:-3}); do worker $i & sleep 2; done
wait
