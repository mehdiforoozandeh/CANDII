#!/bin/bash
# Task t370: the control read of gate G5, and the recalibration study beside it. Rebuilds this
# folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists, so a rerun of
# the finished folder only checks MANIFEST.tsv. Frozen: f142 and f145-f147 cite it. A redo is a
# new task folder.
#
# Steps (this script writes only in this folder):
#   1. control   control/control_read.md  missing -> copy the t370 foreman's note from
#                INSTRUCTIONS/t370_recipe/results/control/, which is where it was written and
#                stays tracked beside the control_summary.tsv and raw/ it was read from. Present
#                -> check it still matches that note. f142 cites the copy here.
#   2. sub-unit  recal_study/  -> its own runall.sh, which pulls from Fir and checks its own
#                MANIFEST.tsv. This folder records only that sub-unit's manifest, so there is one
#                hash per output and not two.
#   3. manifest  MANIFEST.tsv missing -> hash every output
#   4. check     always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

NOTE=../../INSTRUCTIONS/t370_recipe/results/control/control_read.md
OUTS=(control/control_read.md recal_study/MANIFEST.tsv)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. control
if [ ! -s control/control_read.md ]; then
  mkdir -p control
  cp "$NOTE" control/control_read.md
  echo "1 control: copied control_read.md"
elif [ "$(sha control/control_read.md)" != "$(sha "$NOTE")" ]; then
  echo "MISMATCH control/control_read.md differs from $NOTE" >&2; exit 1
else
  echo "1 control: have control/control_read.md"
fi

# 2. sub-unit
bash recal_study/runall.sh

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "3 manifest: wrote MANIFEST.tsv"
fi

# 4. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
