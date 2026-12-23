#!/bin/bash
# t434 holiday: the board (4) prediction store of one model must not outlive its metrics jobs
# (1,705 files; Fir scratch file-count quota). Runs afterany the metrics job and its second pass.
#   holiday_clean.sh <store dir> <score dir>
# <score dir>/SCORED exists: the store is removed if score.sh has not removed it already.
# No SCORED: the store is packed into <store dir>.tar (one file, kept for a rescoring), its listing
# is checked against the file count, then the folder is removed. A store path outside
# /scratch/mforooz/t434/holiday/icc/pred_store/ is refused.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
STORE=${1:?store}; SCORE=${2:?score dir}; STORE=${STORE%/}
case "$STORE" in /scratch/mforooz/t434/holiday/icc/pred_store/*/seed[0-9]*|/scratch/mforooz/t434/iter/icc/pred_store/*/seed[0-9]*) ;; *) echo "refused: $STORE" >&2; exit 2 ;; esac
echo "=== t434 holiday clean $STORE job ${SLURM_JOB_ID:-local} $(date -u)"
[ -d "$STORE" ] || { echo "no store folder: nothing to do"; exit 0; }
if [ -f "$SCORE/SCORED" ]; then rm -rf -- "$STORE"; echo "scored: store removed"; exit 0; fi
n=$(find "$STORE" -type f | wc -l)
tar -cf "$STORE.tar.tmp" -C "$(dirname "$STORE")" "$(basename "$STORE")"
m=$(tar -tf "$STORE.tar.tmp" | grep -vc '/$')
[ "$n" = "$m" ] || { echo "tar holds $m of $n files: store kept" >&2; rm -f "$STORE.tar.tmp"; exit 1; }
mv "$STORE.tar.tmp" "$STORE.tar"; rm -rf -- "$STORE"
echo "not scored: $n files packed into $STORE.tar"
