#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_offwait
#SBATCH --cpus-per-task=1
#SBATCH --mem=1000M
#SBATCH --time=3-00:00:00
#SBATCH --gres=none
# Waiter of the offline verify chain (PI ruling 53). Exits 0 when no job of the comma list NAMES is
# queued or running on 2 checks in a row, 30 min apart, or at DEADLINE (UTC). The verify job depends on
# this job by afterany, so a TIMEOUT of this job also releases it. One squeue call per 30 min.
#   sbatch -o LOG offline_wait.sbatch NAMES DEADLINE
set -u
NAMES=$1; DEADLINE=$2
end=$(date -u -d "$DEADLINE" +%s)
empty=0
while :; do
  [ "$(date -u +%s)" -ge "$end" ] && { echo "$(date -u +%FT%TZ) deadline $DEADLINE reached"; exit 0; }
  if out=$(squeue -u "$USER" -h -r -n "$NAMES" -o %i 2>&1); then
    n=$(printf '%s' "$out" | grep -c .)
    if [ "$n" -eq 0 ]; then empty=$((empty + 1)); else empty=0; fi
  else
    n=error; empty=0; echo "squeue failed: $out"
  fi
  echo "$(date -u +%FT%TZ) jobs of $NAMES: $n; empty checks in a row: $empty"
  [ "$empty" -ge 2 ] && { echo "processing finished"; exit 0; }
  sleep 1800
done
