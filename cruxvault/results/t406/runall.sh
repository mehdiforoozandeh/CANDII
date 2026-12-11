#!/bin/bash
# t406 miniCANDI's genome-wide correlation gap on the EIC boards. Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists; a rerun of
# the finished folder only checks MANIFEST.tsv.
#
# Steps (clusters: Nibi for the blind board, Fir for the validation board):
#   1. index     tracks.tsv missing -> tools/t406/build_index.py build (reads small text files on
#                both clusters, opens no track); index_check.txt missing -> build_index.py check
#                (a remote `test -e` per path column and cluster)
#   2. chunks    every */runall.sh below this folder, in name order. Each submits only when its
#                own JOBS.txt is absent and prints `PENDING <ids>` or `PULLED <n> files` last.
#                Any PENDING -> print it last and exit 0 (no manifest yet)
#   3. manifest  MANIFEST.tsv missing -> hash every output (every .tsv and .txt in this folder
#                tree except MANIFEST.tsv; runall.sh files and hand-written .md are not outputs)
#   4. check     always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# Deviation from AGENTS.md 4.11 rule 4: the bulk outputs live under /scratch/mforooz/t406 on each
# cluster (PI rule: reproducible bulk goes on scratch), as cruxvault/results/t404/runall.sh did.
# ssh exit 69 or 255 means the tunnel is down: run `hpc up <cluster>`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
[ -x "$PY" ] || PY=python3

sha() {
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. index
if [ ! -s tracks.tsv ]; then
  "$PY" "$REPO/tools/t406/build_index.py" build --out tracks.tsv
  echo "1 index: wrote tracks.tsv"
fi
if [ ! -s index_check.txt ]; then
  "$PY" "$REPO/tools/t406/build_index.py" check --index tracks.tsv --out index_check.txt >/dev/null
  echo "1 index: wrote index_check.txt"
fi

# 2. chunks
pending=""
for s in */runall.sh; do
  [ -e "$s" ] || continue
  last=$(bash "$s" | tail -1)
  echo "2 chunks: $(dirname "$s"): $last"
  case "$last" in PENDING*) pending+="${pending:+ }${last#PENDING }" ;; esac
done
if [ -n "$pending" ]; then
  echo "PENDING $pending"
  exit 0
fi

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    find . -type f \( -name '*.tsv' -o -name '*.txt' \) ! -name MANIFEST.tsv ! -name '*.tmp' \
      | sed 's|^\./||' | LC_ALL=C sort | while read -r f; do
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
  if [ ! -f "$path" ] || [ "$(sha "$path")" != "$want" ]; then
    echo "MISMATCH $path"; bad=$((bad + 1))
  fi
done < MANIFEST.tsv
echo "check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
