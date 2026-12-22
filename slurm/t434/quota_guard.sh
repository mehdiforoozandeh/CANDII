#!/bin/bash
# t434 file-count guard for Fir /scratch (project quota 83105363, limit 1,000,000 files).
# Once an hour: read the file count. At HOLD or more, `scontrol hold` the PENDING jobs of this
# user whose name matches PATTERN (holiday programme and holiday blind jobs only). Below RELEASE,
# release the jobs this guard held (and only those: their ids are in $STATE). A running job is
# never touched; no job is cancelled. One log file. Runs as a 1-CPU job; a second copy chained
# with --dependency=afterany covers the second week.
#   T434_GUARD_HOLD (975000)  T434_GUARD_RELEASE (950000)  T434_GUARD_PATTERN  T434_GUARD_ONCE=1
#   T434_GUARD_DIR (/scratch/mforooz/t434/guard)  T434_GUARD_HOURS (167)
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=1
#SBATCH --mem=500M
#SBATCH --time=7-00:00:00
set -u
HOLD=${T434_GUARD_HOLD:-975000}
RELEASE=${T434_GUARD_RELEASE:-950000}
PATTERN=${T434_GUARD_PATTERN:-^t434_(h|hb)(_|$)}
DIR=${T434_GUARD_DIR:-/scratch/mforooz/t434/guard}
HOURS=${T434_GUARD_HOURS:-167}
LOG=$DIR/guard.log
STATE=$DIR/held.txt
mkdir -p "$DIR"; touch "$STATE"
log() { echo "$(date '+%F %T') job=${SLURM_JOB_ID:-local} $*" >> "$LOG"; }

tick() {
  local files ids id
  files=$(lfs quota -q -p 83105363 /scratch 2>/dev/null | awk '{gsub(/\*/,"",$6); print $6; exit}')
  if ! [[ "$files" =~ ^[0-9]+$ ]]; then log "quota unreadable; no action"; return; fi
  if [ "$files" -ge "$HOLD" ]; then
    # %F = array job id (one line per pending array), %i for plain jobs gives the same number
    ids=$(squeue -u mforooz -h -t PD -o '%F %j' | awk -v p="$PATTERN" '$2 ~ p {print $1}' | sort -u)
    for id in $ids; do
      if scontrol hold "$id" >> "$LOG" 2>&1; then
        grep -qx "$id" "$STATE" || echo "$id" >> "$STATE"
      fi
    done
    log "files=$files >= $HOLD HOLD pattern=$PATTERN held: $(echo $ids)"
  elif [ "$files" -lt "$RELEASE" ] && [ -s "$STATE" ]; then
    ids=$(cat "$STATE")
    for id in $ids; do scontrol release "$id" >> "$LOG" 2>&1; done
    : > "$STATE"
    log "files=$files < $RELEASE RELEASE released: $(echo $ids)"
  else
    log "files=$files ok (hold>=$HOLD release<$RELEASE) holding: $(tr '\n' ' ' < "$STATE")"
  fi
}

if [ "${T434_GUARD_ONCE:-0}" = 1 ]; then tick; exit 0; fi
log "guard start hold=$HOLD release=$RELEASE pattern=$PATTERN hours=$HOURS"
for _ in $(seq "$HOURS"); do tick; sleep 3600; done
tick
log "guard end"
