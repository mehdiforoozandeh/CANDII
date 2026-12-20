#!/bin/bash
# Close-out E4: the ladder versus the crossed mixed model at the fine band (H3K36me3). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists, so a rerun of
# the finished folder only checks MANIFEST.tsv. Frozen: a finding cites this folder. A redo is a
# new task folder.
#
# Steps (cluster: Nibi; this script writes only in this folder):
#   1. pull       each missing output -> rsync from $SRC on Nibi
#   2. big        the 4 tables of this folder that are over the 1 MB cap stay on Nibi and are
#                 MANIFEST.tsv rows there. This step pulls one back only when it is missing and
#                 you ask for it by name: `bash runall.sh <path>`. The ladder.md, ladder.tsv,
#                 telescoping.tsv and COMPARE.md beside them are the small reads of the same
#                 run and are tracked, so nothing in the folder's prose stops resolving.
#   3. manifest   MANIFEST.tsv        missing -> hash every output
#   4. check      always: re-hash every MANIFEST.tsv row whose `where` is git, print MISMATCH,
#                 exit 1 on any; a row on the cluster is checked only when its file is here
# The outputs are the diag_*.json of Nibi jobs 27608832, 27609106, 27609414 (kit COE4, script tools/onion_eval/diag_e4_mixed.py). The Nibi directory is the script's copy named in E4_MIXED_DIAG.md; it is not checked from here.
# Hand-written files (E4_MIXED_DIAG.md) are not outputs.
# ssh exit 69 or 255 means the tunnel is down: run `hpc up nibi`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=nibi
SRC=/project/def-maxwl/mforooz/ONION/CO-E4/diag
OUTPUTS=(diag_H3K36me3_fine.json diag_moments.json diag_same_pairs.json)
CO=/project/def-maxwl/mforooz/ONION
# <local path>|<Nibi path>: over the cap, so these live on the cluster
BIG=(
  "ladder_2026-11-18/layers.tsv|$CO/CO-E4/layers/layers.tsv"
  "ladder_2026-11-18/pair_values.tsv.gz|$CO/CO-E4/layers/pair_values.tsv.gz"
  "ladder_two_sided_2026-11-18/tables_eic_v1_2x/measurements.tsv|$CO/CO-D2/tables/eic_v1_2x/measurements.tsv"
  "ladder_two_sided_2026-11-18/tables_eic_v1_2x/pairs.tsv|$CO/CO-D2/tables/eic_v1_2x/pairs.tsv"
)
WANT=${1:-}

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. pull
for f in "${OUTPUTS[@]}"; do
  [ -s "$f" ] && continue
  rc=0; rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC/$f" . || rc=$?
  if [ "$rc" = 255 ]; then echo "the tunnel to $H is down: run 'hpc up $H', then rerun" >&2; exit 255; fi
  [ "$rc" = 0 ] || { echo "rsync $SRC/$f failed; rerun the job named in E4_MIXED_DIAG.md" >&2; exit 1; }
  echo "1 pull: $f"
done

# 2. big
if [ -n "$WANT" ]; then
  got=0
  for e in "${BIG[@]}"; do
    [ "${e%%|*}" = "$WANT" ] || continue
    got=1
    if [ -s "$WANT" ]; then echo "2 big: have $WANT"; break; fi
    mkdir -p "$(dirname "$WANT")"
    rc=0; rsync -a -e 'ssh -o BatchMode=yes' "$H:${e#*|}" "$WANT" || rc=$?
    if [ "$rc" = 255 ]; then echo "the tunnel to $H is down: run 'hpc up $H', then rerun" >&2; exit 255; fi
    [ "$rc" = 0 ] || { echo "rsync ${e#*|} failed; rerun the job named in E4_MIXED_DIAG.md" >&2; exit 1; }
    echo "2 big: pulled $WANT"
    break
  done
  [ "$got" = 1 ] || { echo "$WANT is not one of this folder's cluster rows; see MANIFEST.tsv" >&2; exit 1; }
fi

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTPUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
    for e in "${BIG[@]}"; do
      r="${e#*|}"
      printf '%s\t%s\t%s\t%s\n' "${e%%|*}" \
        "$(ssh -o BatchMode=yes $H "stat -c %s $r")" \
        "$(ssh -o BatchMode=yes $H "sha256sum $r" | cut -d' ' -f1)" "$H:$r"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "3 manifest: wrote MANIFEST.tsv"
fi

# 4. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  [ "$where" = git ] || [ -s "$path" ] || continue
  n=$((n + 1))
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
