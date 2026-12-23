#!/bin/bash
# t434 holiday: ONE job in place of a second-pass array (Fir counts every array task against the
# per-user limit of about 5,000 queued tasks). It runs the array's job body once per task id, one
# after the other, with SLURM_ARRAY_TASK_ID set as the array would set it. The bodies skip finished
# work (a stored chromosome, a blended core, a scored track), so a healthy first pass costs one
# environment set-up per id. A failing id is logged and does not stop the loop; the job itself ends
# 0 so that nothing behind it is cancelled (the next step checks the files).
#   holiday_sweep.sh <first id> <last id> <body> [body args...]
# Each id gets its own $SLURM_TMPDIR subfolder (the bodies build a virtualenv there), removed after.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -uo pipefail
A=${1:?first id}; B=${2:?last id}; BODY=${3:?job body}; shift 3
[ -s "$BODY" ] || { echo "no job body $BODY" >&2; exit 2; }
BASE=${SLURM_TMPDIR:?SLURM_TMPDIR}
echo "=== t434 holiday sweep job ${SLURM_JOB_ID:-local} ids $A-$B body $BODY host=$(hostname) $(date -u)"
bad=0
for i in $(seq "$A" "$B"); do
  mkdir -p "$BASE/sweep_$i"
  if SLURM_TMPDIR="$BASE/sweep_$i" SLURM_ARRAY_TASK_ID=$i bash "$BODY" "$@"; then echo "SWEEP id $i ok $(date -u)"
  else echo "SWEEP id $i FAILED rc=$? $(date -u)"; bad=$((bad + 1)); fi
  rm -rf "$BASE/sweep_$i"
done
echo "=== sweep done: $bad of $((B - A + 1)) ids failed $(date -u)"
exit 0
