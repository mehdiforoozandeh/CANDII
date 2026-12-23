#!/bin/bash
# Close-out D2: add-on tables of eic_v1_2 with the second experiments (prep). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists, so a rerun of
# the finished folder only checks MANIFEST.tsv. Frozen: a finding cites this folder. A redo is a
# new task folder.
#
# Steps (cluster: Nibi; this script writes only in this folder):
#   1. pull       each missing output -> rsync from $SRC on Nibi
#   2. layers     layers_2026-11-18/layers.tsv (4.3 MB, 22,801 rows) is over the 1 MB cap, so it
#                 stays on Nibi as a MANIFEST.tsv row and is pulled only when it is missing.
#   3. digest     layers_2026-11-18/layers_pooled.tsv missing -> the pooled rows of layers.tsv
#                 (pooled_by_class 1, stratum all, band all), which carry the second-experiment
#                 intervals f120 cites and the DNase-seq rows at 15,201 reads. f120's evidence
#                 is this digest; the full table behind it is the manifest row of step 2.
#   4. manifest   MANIFEST.tsv        missing -> hash every output
#   5. check      always: re-hash every MANIFEST.tsv row whose `where` is git, print MISMATCH,
#                 exit 1 on any; a row on the cluster is checked only when its file is here
# The output is the log of Nibi job 27601259 (kit COD2, out /project/def-maxwl/mforooz/ONION/CO-D2, per the log header). The log's own Nibi path is not recorded; $SRC is the item root.
# Hand-written files (D2_PREP.md) are not outputs.
# ssh exit 69 or 255 means the tunnel is down: run `hpc up nibi`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=nibi
SRC=/project/def-maxwl/mforooz/ONION/CO-D2
OUTPUTS=(co_d2_prep_27601259.log)
LAYERS=layers_2026-11-18/layers.tsv          # over the cap: lives at $LAYERS_SRC
LAYERS_SRC=/project/def-maxwl/mforooz/ONION/CO-D2/layers/layers.tsv
DIGEST=layers_2026-11-18/layers_pooled.tsv

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. pull
for f in "${OUTPUTS[@]}"; do
  [ -s "$f" ] && continue
  rc=0; rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC/$f" . || rc=$?
  if [ "$rc" = 255 ]; then echo "the tunnel to $H is down: run 'hpc up $H', then rerun" >&2; exit 255; fi
  [ "$rc" = 0 ] || { echo "rsync $SRC/$f failed; rerun the job named in D2_PREP.md" >&2; exit 1; }
  echo "1 pull: $f"
done

# 2. layers
if [ ! -s "$LAYERS" ] && [ ! -s "$DIGEST" ]; then
  mkdir -p "$(dirname "$LAYERS")"
  rc=0; rsync -a -e 'ssh -o BatchMode=yes' "$H:$LAYERS_SRC" "$LAYERS" || rc=$?
  if [ "$rc" = 255 ]; then echo "the tunnel to $H is down: run 'hpc up $H', then rerun" >&2; exit 255; fi
  [ "$rc" = 0 ] || { echo "rsync $LAYERS_SRC failed; rerun the job named in D2_PREP.md" >&2; exit 1; }
  echo "2 layers: pulled $LAYERS"
fi

# 3. digest
if [ ! -s "$DIGEST" ]; then
  [ -s "$LAYERS" ] || { echo "$LAYERS is needed to write $DIGEST; it is on $H at $LAYERS_SRC" >&2; exit 1; }
  awk -F'\t' 'NR == 1 || ($2 == "1" && $3 == "all" && $4 == "all")' "$LAYERS" > "$DIGEST.tmp"
  mv "$DIGEST.tmp" "$DIGEST"
  echo "3 digest: wrote $DIGEST"
fi

# 4. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTPUTS[@]}" "$DIGEST"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
    printf '%s\t%s\t%s\t%s\n' "$LAYERS" \
      "$(ssh -o BatchMode=yes $H "stat -c %s $LAYERS_SRC")" \
      "$(ssh -o BatchMode=yes $H "sha256sum $LAYERS_SRC" | cut -d' ' -f1)" \
      "$H:$LAYERS_SRC"
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "4 manifest: wrote MANIFEST.tsv"
fi

# 5. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  [ "$where" = git ] || [ -s "$path" ] || continue
  n=$((n + 1))
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "5 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
