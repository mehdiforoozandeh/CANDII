#!/bin/bash
# t406 F1: rebuild. No arguments; skips what exists. Jobs already submitted are in JOBS.txt (never resubmit).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); REPO=$(cd "$HERE/../../../.." && pwd)
ROOT=/scratch/mforooz/t406/F1; SSH=(ssh -o BatchMode=yes nibi)
PY=${PY:-python3}
# 1. stage code and list (Nibi)
"${SSH[@]}" "mkdir -p $ROOT/code $ROOT/logs $ROOT/out"
rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/blindtruth.py" "$HERE/make_list.sh" "$HERE/blindtruth.sbatch" nibi:$ROOT/code/
"${SSH[@]}" "cd $ROOT && [ -s list.tsv ] || bash code/make_list.sh list.tsv"
# 2. submit only if no job id is recorded and outputs are missing
n=$("${SSH[@]}" "ls $ROOT/out/*.json 2>/dev/null | wc -l")
if [ "$n" -lt 147 ] && ! grep -q '^[0-9]' "$HERE/JOBS.txt"; then
  "${SSH[@]}" "cd $ROOT && sbatch --parsable --array=0-146%12 code/blindtruth.sbatch" | tee -a "$HERE/JOBS.txt"; exit 0
fi
[ "$n" -ge 147 ] || { echo "waiting: $n/147 outputs; jobs in JOBS.txt"; exit 0; }
# 3. pull and collect
mkdir -p "$HERE/out"
rsync -a -e 'ssh -o BatchMode=yes' "nibi:$ROOT/out/" "$HERE/out/"
[ -s "$HERE/track_fits.tsv" ] || "$PY" "$REPO/tools/t406/blindtruth.py" collect --dir "$HERE/out" --out "$HERE/track_fits.tsv"
[ -s "$HERE/truth_depth.tsv" ] || "$PY" "$REPO/tools/t406/blindtruth.py" table --fits "$HERE/track_fits.tsv" \
   --meta "$HERE/pi_encode_meta.tsv" --pi "$HERE/pi_depth_compare.tsv" --out "$HERE/truth_depth.tsv"
