#!/bin/bash
# t406: copy tools/t406/ to <cluster>:/scratch/mforooz/t406/code/tools/t406/.
#   bash tools/t406/deploy.sh <nibi|fir>
# Run on the cluster from /scratch/mforooz/t406/code as `python -m tools.t406.<module>`.
# ssh exit 69 or 255 means the tunnel is down.
set -uo pipefail
H=${1:?usage: deploy.sh nibi|fir}
case "$H" in nibi|fir) ;; *) echo "usage: deploy.sh nibi|fir" >&2; exit 2 ;; esac
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/"
D=/scratch/mforooz/t406/code/tools/t406/
ssh -o BatchMode=yes "$H" "mkdir -p $D"; rc=$?
if [ "$rc" = 0 ]; then
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$SRC" "$H:$D"; rc=$?
fi
if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
  echo "ssh $H exited $rc: the tunnel is down. Run \`hpc up $H\`, then rerun." >&2
  exit "$rc"
fi
[ "$rc" = 0 ] || { echo "deploy to $H failed ($rc)" >&2; exit "$rc"; }
echo "deployed tools/t406 -> $H:$D"
