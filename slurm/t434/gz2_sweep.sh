#!/bin/bash
# t434 gz2 sweeper: ONE job that runs an array job body serially over task ids <first>..<last>
# (Fir counts every array task against the per-user limit of queued tasks, 2026-12-22).
#   gz2_sweep.sh <first> <last> <job body> [body arguments ...]
# Each id runs as `SLURM_ARRAY_TASK_ID=<id> bash <body> ...` in its own process; a failing id is
# logged and the loop goes on. SWEEP_VAR names another variable to set (default
# SLURM_ARRAY_TASK_ID) and SWEEP_SUFFIX is appended to the id (ONION_SHARD with "/8"). The bodies
# skip finished work, so a sweep behind a finished array costs minutes. Exit 0 if no id failed.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -u
A=${1:?first id}; B=${2:?last id}; BODY=${3:?job body}; shift 3
VAR=${SWEEP_VAR:-SLURM_ARRAY_TASK_ID}; SUF=${SWEEP_SUFFIX:-}
echo "=== t434 gz2 sweep $A..$B of $BODY job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
bad=0
for i in $(seq "$A" "$B"); do
  echo "--- sweep $VAR=$i$SUF $(date -u)"
  env "$VAR=$i$SUF" bash "$BODY" "$@" || { bad=$((bad + 1)); echo "--- sweep: $VAR=$i$SUF FAILED" >&2; }
done
echo "=== sweep done $(date -u), $bad of $((B - A + 1)) ids failed"
[ "$bad" = 0 ]
