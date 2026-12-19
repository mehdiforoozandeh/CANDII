#!/bin/bash
# t434 final miniCANDI EIC recipe. Rebuilds this folder:
#
#   bash runall.sh            (no arguments; `--status` is passed on to every child)
#
# 1. children  every <folder>/runall.sh one level below, in name order. Each child skips what
#              exists and never resubmits a recorded job (cruxvault/results/t434/arms and rivals
#              call their own children one level further down).
# 2. check     re-hash every `git` row of MANIFEST.tsv; print MISMATCH and exit 1 on any.
# Builders never edit MANIFEST.tsv; the recorder writes its rows.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

sha() {
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

for child in */runall.sh; do
  [ -e "$child" ] || continue
  echo "== ${child%/runall.sh}"
  bash "$child" ${@+"$@"}
done

bad=0
while IFS=$'\t' read -r path _bytes want where; do
  [ "$where" = git ] || continue
  if [ ! -f "$path" ] || [ "$(sha "$path")" != "$want" ]; then
    echo "MISMATCH $path"; bad=1
  fi
done < <(tail -n +2 MANIFEST.tsv)
[ "$bad" = 0 ] || exit 1
echo "t434 runall: MANIFEST.tsv checked"
