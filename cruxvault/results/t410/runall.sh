#!/bin/bash
# t410 late-fusion tuning sweep (child of t409): ontology neighbour pool, validation sparse set,
# chr1, chr8, chr21, EIC-fair protocol. Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists.
# Steps:
#   1. scores   scores/<setting>.tsv missing -> pull from Fir /scratch/mforooz/t409/sweep/scores
#               (jobs: slurm/t409/submit_late_sweep.sh; ids in DECISIONS.md 2026-12-11)
#   2. compare  compare/<setting>.tsv missing -> tools/t409/score3.py compare against the seed-0
#               control (../t409/scores/control/sparse.tsv, frozen) on the targets both cover
#   2b. compare/k5_w0.5_vs_noneigh_w0.5.tsv: the first pass's late fusion against the no-neighbour
#      regression blend, paired, so the gain the neighbours add
#   3. manifest MANIFEST.tsv missing -> hash every .tsv output
#   4. check    always: re-hash every MANIFEST.tsv row, exit 1 on any mismatch
# Settings: k<n>_w<w> = n nearest cells, control blend weight w (k5_w0.5 is t409's late_ontology);
# noneigh_w0.5 = the regression without nearest-cell features, blended at 0.5.
# ssh exit 69 or 255 means the tunnel is down: run `hpc up fir`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
[ -x "$PY" ] || PY=python3
export PYTHONPATH="$REPO/src:$REPO"
INDEX="$REPO/cruxvault/results/t406/tracks.tsv"
CTL=../t409/scores/control/sparse.tsv
SETTINGS=(k5_w0 k5_w0.25 k5_w0.375 k5_w0.625 k5_w0.75 noneigh_w0.5 k2_w0.5 k10_w0.5)
sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
        else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
mkdir -p scores compare
for s in "${SETTINGS[@]}"; do
  [ -s "scores/$s.tsv" ] || { rsync -a -e 'ssh -o BatchMode=yes' \
    "fir:/scratch/mforooz/t409/sweep/scores/$s.tsv" "scores/$s.tsv"; echo "1 scores: pulled $s"; }
done
for s in "${SETTINGS[@]}"; do
  out="compare/$s.tsv"; [ -s "$out" ] && continue
  tmp=$(mktemp)
  awk -F'\t' 'NR==FNR{if(FNR>1)keep[$1]=1; next} FNR==1||($1 in keep)' "scores/$s.tsv" "$CTL" > "$tmp"
  "$PY" -m tools.t409.score3 compare --arm "scores/$s.tsv" --control "$tmp" --index "$INDEX" \
    --out "$out" >/dev/null
  rm -f "$tmp"; echo "2 compare: wrote $out"
done
# 2b. paired test of the neighbours: t409's late_ontology (k = 5, w = 0.5) against noneigh_w0.5
out=compare/k5_w0.5_vs_noneigh_w0.5.tsv
[ -s "$out" ] || { "$PY" -m tools.t409.score3 compare --arm ../t409/scores/late_ontology/sparse.tsv \
  --control scores/noneigh_w0.5.tsv --index "$INDEX" --out "$out" >/dev/null; echo "2b compare: wrote $out"; }
if [ ! -s MANIFEST.tsv ]; then
  { printf 'path\tbytes\tsha256\twhere\n'
    find . -type f -name '*.tsv' ! -name MANIFEST.tsv | sed 's|^\./||' | LC_ALL=C sort | while read -r f; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"; done
  } > MANIFEST.tsv.tmp && mv MANIFEST.tsv.tmp MANIFEST.tsv; echo "3 manifest: wrote MANIFEST.tsv"
fi
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue; n=$((n + 1))
  { [ -f "$path" ] && [ "$(sha "$path")" = "$want" ]; } || { echo "MISMATCH $path"; bad=$((bad + 1)); }
done < MANIFEST.tsv
echo "check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
