#!/bin/bash
# QC v2 floor quantile D37 (t412, builder C13g): the effect floor of D36 re-chosen by a real-only
# rule, and the one rescore of the stored round-4/5/6 synthetic sets and v4_small / v5_small.
# The bar changed after one scoring: q 0.95 first (D36, ../t412_qc2_floor, frozen), then this.
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv. Everything is local: no Slurm, no track is reloaded.
#
# Steps (this script writes only in this folder; needs numpy and h5py, e.g. the candii env):
#   1. floor     CALIBRATION.md, qc2_calibration.json   missing -> realism2.py refloor on the
#                committed D36 calibration ../t412_qc2_floor/qc2_calibration.json (real events
#                of Solar job 513583). Committed alone (0ced9f5c), before step 2 ran: the commit
#                order is the proof that the floor was fixed first.
#   2. rescore   rescore.json   missing -> python rescore.py (QC only, stored qc2.json of each set)
#   3. size      size.json      missing -> python size.py (set-size trend of the real effect)
#   FLOOR.md is written by hand from the files above; it is only hashed.
#   4. manifest  MANIFEST.tsv   missing -> hash every output
#   5. check     always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT=$(cd ../../.. && pwd)
OUTS=(CALIBRATION.md qc2_calibration.json rescore.json size.json FLOOR.md)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. floor
if [ ! -s qc2_calibration.json ] || [ ! -s CALIBRATION.md ]; then
  PYTHONPATH="$ROOT/src:$ROOT/tools" python "$ROOT/tools/t412/realism2.py" refloor \
    --calibration ../t412_qc2_floor/qc2_calibration.json --out .
fi
echo "1 floor: have CALIBRATION.md qc2_calibration.json"

# 2. rescore
[ -s rescore.json ] || python rescore.py
echo "2 rescore: have rescore.json"

# 3. size
[ -s size.json ] || python size.py
echo "3 size: have size.json"
[ -s FLOOR.md ] || { echo "FLOOR.md missing (hand-written; restore it from git)" >&2; exit 1; }

# 4. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "4 manifest: wrote MANIFEST.tsv"
fi

# 5. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  got=$(sha "$path")
  if [ "$got" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "5 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
