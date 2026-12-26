#!/bin/bash
# t434 masking: one lane. It takes items (arm, seed, --set JSON members) from the shared list
# $E/queue.tsv in order, one at a time, until none is left or 7 h have passed. An item is claimed
# by a folder $E/claims/<arm>_s<seed> that holds the job id; a claim of a job that no longer exists
# is taken over, and a requeued lane takes its own claim again. Rerun-safe (masking_solar.sh).
#   sbatch [-p cs-gpu-research] -J t434_m_lane<k> -o $E/logs/%x-%j.out masking_lane_solar.sh
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-08:00
#SBATCH --requeue
set -uo pipefail
E=/project/compbio-lab/mfa76/explore/masking
ME=${SLURM_JOB_ID:?}
START=$(date +%s)
mkdir -p $E/claims $E/failed
trap 'rm -rf /localscratch/$USER/t434m_$ME' EXIT TERM
while [ $(( $(date +%s) - START )) -lt 25200 ]; do
  PICK=""
  while IFS=$'\t' read -r ARM SEED EXTRA; do
    [ -n "$ARM" ] || continue
    [ -f $E/out/${ARM}_s${SEED}.ok ] && continue
    [ -f $E/failed/${ARM}_s${SEED} ] && continue      # failed once: not retried
    C=$E/claims/${ARM}_s${SEED}
    if mkdir $C 2>/dev/null; then echo $ME > $C/job; PICK=1; break; fi
    OWNER=$(cat $C/job 2>/dev/null || echo none)
    if [ "$OWNER" = "$ME" ]; then PICK=1; break; fi
    if [ "$OWNER" != none ] && [ -z "$(squeue -h -j $OWNER 2>/dev/null)" ]; then echo $ME > $C/job; PICK=1; break; fi
  done < ${QUEUE:-$E/queue.tsv}
  [ -n "$PICK" ] || { echo "=== lane $ME: no item left $(date)"; break; }
  echo "=== lane $ME takes $ARM seed $SEED [$EXTRA] $(date)"
  bash $E/code/slurm/t434/${BODY:-masking_solar.sh} "$ARM" "$SEED" "$EXTRA" || echo "=== lane $ME: FAILED $ARM seed $SEED"
  [ -f $E/out/${ARM}_s${SEED}.ok ] || touch $E/failed/${ARM}_s${SEED}
done
