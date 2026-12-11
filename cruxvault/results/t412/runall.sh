#!/bin/bash
# t412 (child of t409): seed replicate of the neighbour test. The seed-1 control fine-tune blended
# at weight 0.625 with the ontology and the random-neighbour regressions (k = 5); validation
# sparse set, 41 of 43 targets, chr1, chr8, chr21, EIC-fair, scored with seed 1's cov.
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists.
#   1. scores   pull Fir /scratch/mforooz/t409/sweep/scores/s1_{ontology,random}_w0.625.tsv
#               (slurm/t409/submit_late_seed1.sh, jobs 9922997, 9922998)
#   2. compare  score3 compare, paired bootstrap of the median per-target delta, against the
#               seed-1 control (../t409/scores/control_s1/sparse.tsv, frozen) and against each other
#   3. manifest, 4. check
# ssh exit 69 or 255 means the tunnel is down: run `hpc up fir`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
[ -x "$PY" ] || PY=python3
export PYTHONPATH="$REPO/src:$REPO"
INDEX="$REPO/cruxvault/results/t406/tracks.tsv"
CTL=../t409/scores/control_s1/sparse.tsv
sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
        else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
mkdir -p scores compare
for s in s1_ontology_w0.625 s1_random_w0.625; do
  [ -s "scores/$s.tsv" ] || { rsync -a -e 'ssh -o BatchMode=yes' \
    "fir:/scratch/mforooz/t409/sweep/scores/$s.tsv" "scores/$s.tsv"; echo "1 scores: pulled $s"; }
done
cmp() {
  [ -s "$1" ] && return 0
  local tmp; tmp=$(mktemp)
  awk -F'\t' 'NR==FNR{if(FNR>1)keep[$1]=1; next} FNR==1||($1 in keep)' "$2" "$3" > "$tmp"
  "$PY" -m tools.t409.score3 compare --arm "$2" --control "$tmp" --index "$INDEX" --out "$1" >/dev/null
  rm -f "$tmp"; echo "2 compare: wrote $1"
}
cmp compare/s1_ontology_vs_control_s1.tsv scores/s1_ontology_w0.625.tsv "$CTL"
cmp compare/s1_random_vs_control_s1.tsv scores/s1_random_w0.625.tsv "$CTL"
cmp compare/s1_ontology_vs_random.tsv scores/s1_ontology_w0.625.tsv scores/s1_random_w0.625.tsv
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
