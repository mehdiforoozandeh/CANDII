#!/bin/bash
# t434 iter: file-count check before a job body runs (Fir /scratch project quota 83105363, limit
# 1,000,000 files; the holiday guard holds t434_h_* at 975,000). At T434_ITER_HOLD files or more
# this job writes nothing: it checks again every 20 minutes for up to T434_ITER_WAIT_MIN minutes,
# then exits 75 (a later pass or resume job of the chain does the work). An unreadable quota does
# not block.   iter_guard.sh <job body> <args...>
#SBATCH --account=def-maxwl
#SBATCH --gres=none
HOLD=${T434_ITER_HOLD:-975000}; WAIT=${T434_ITER_WAIT_MIN:-120}; t=0
while :; do
  files=$(lfs quota -q -p 83105363 /scratch 2>/dev/null | awk '{gsub(/\*/,"",$6); print $6; exit}')
  if ! [[ "$files" =~ ^[0-9]+$ ]] || [ "$files" -lt "$HOLD" ]; then break; fi
  if [ "$t" -ge "$WAIT" ]; then echo "iter_guard: $files files >= $HOLD after $t min; nothing written, exit 75"; exit 75; fi
  sleep 1200; t=$((t + 20))
done
exec bash "$@"
