#!/bin/bash
# t434 iter: run an array job body for several task ids in ONE job, one after the other (Fir
# counts every array task against the per-user limit of about 5,000 queued tasks).
#   iter_sweep.sh all:<n> <body> <args...>      ids 0 .. n-1
#   iter_sweep.sh chunk:<m>:<n> <body> <args...>  as an array task i: ids i*m .. i*m+m-1, below n
# Each id runs `SLURM_ARRAY_TASK_ID=<id> bash <body> <args...>`; the bodies read the id only from
# that variable and skip finished work. A failing id does not stop the loop; the job exits 1 at
# the end if any id failed.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
SPEC=${1:?all:<n> or chunk:<m>:<n>}; shift
case "$SPEC" in
  all:*) lo=0; hi=${SPEC#all:} ;;
  chunk:*:*) m=${SPEC#chunk:}; n=${m#*:}; m=${m%%:*}; lo=$(( ${SLURM_ARRAY_TASK_ID:?chunk needs an array task} * m )); hi=$(( lo + m )); [ "$hi" -le "$n" ] || hi=$n ;;
  *) echo "iter_sweep: bad spec $SPEC" >&2; exit 2 ;;
esac
bad=0
for ((i = lo; i < hi; i++)); do
  echo "=== iter_sweep id $i of [$lo, $hi) $(date -u)"
  SLURM_ARRAY_TASK_ID=$i bash "$@" || { echo "iter_sweep: id $i FAILED" >&2; bad=$((bad + 1)); }
done
echo "=== iter_sweep done, $bad failed $(date -u)"
[ "$bad" = 0 ]
