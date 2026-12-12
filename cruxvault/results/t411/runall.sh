#!/bin/bash
# t411 (child of t409): is late fusion's neighbour gain real? Ontology/empirical/random neighbour
# pools, validation sparse set (41 of 43 targets), pilot chromosomes chr1, chr8, chr21, EIC-fair.
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists.
#   1. scores   pull from Fir /scratch/mforooz/t409: check/scores/<setting>_<chrom>.tsv (one
#               chromosome each) and sweep/scores/<setting>.tsv (three chromosomes); jobs
#               slurm/t409/submit_late_check.sh, ids in DECISIONS.md 2026-12-11
#   2. loco     held-out pilot chromosome: for each chromosome H, pick the control blend weight w
#               (k = 5, ontology) with the largest mean over the other two chromosomes of the
#               median per-target delta against the control; write loco/choice.tsv; then
#               compare/loco_<H>.tsv scores the chosen w on H against the control
#   3. compare  paired tests (score3 compare, paired bootstrap of the median per-target delta)
#   4. manifest, 5. check as in ../t409/runall.sh
# ssh exit 69 or 255 means the tunnel is down: run `hpc up fir`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
[ -x "$PY" ] || PY=python3
export PYTHONPATH="$REPO/src:$REPO"
INDEX="$REPO/cruxvault/results/t406/tracks.tsv"
F=fir:/scratch/mforooz/t409
PERCHROM=(control k5_w0 k5_w0.25 k5_w0.375 k5_w0.5 k5_w0.625 k5_w0.75 noneigh_w0.5)
WEIGHTS=(0 0.25 0.375 0.5 0.625 0.75)
THREE=(noneigh_w0.625 emp_w0.625 random_w0.625 random_w0.5)
sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
        else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
mkdir -p scores/perchrom scores/three compare loco
get() { [ -s "$2" ] || { rsync -a -e 'ssh -o BatchMode=yes' "$1" "$2"; echo "1 scores: pulled $2"; }; }
for s in "${PERCHROM[@]}"; do for c in chr1 chr8 chr21; do
  get "$F/check/scores/${s}_$c.tsv" "scores/perchrom/${s}_$c.tsv"; done; done
for s in "${THREE[@]}"; do get "$F/sweep/scores/$s.tsv" "scores/three/$s.tsv"; done
cmp() {  # out arm control: the control filtered to the arm's tracks
  [ -s "$1" ] && return 0
  local tmp; tmp=$(mktemp)
  awk -F'\t' 'NR==FNR{if(FNR>1)keep[$1]=1; next} FNR==1||($1 in keep)' "$2" "$3" > "$tmp"
  "$PY" -m tools.t409.score3 compare --arm "$2" --control "$tmp" --index "$INDEX" --out "$1" >/dev/null
  rm -f "$tmp"; echo "compare: wrote $1"
}
# 2. loco: per-chromosome deltas of every weight, then the pick
for w in "${WEIGHTS[@]}"; do for c in chr1 chr8 chr21; do
  cmp "loco/k5_w${w}_$c.tsv" "scores/perchrom/k5_w${w}_$c.tsv" "scores/perchrom/control_$c.tsv"; done; done
if [ ! -s loco/choice.tsv ]; then
  "$PY" - "${WEIGHTS[@]}" <<'PY'
import csv, sys
ws, chroms = sys.argv[1:], ["chr1", "chr8", "chr21"]
med = {(w, c): float(next(r for r in csv.DictReader(open(f"loco/k5_w{w}_{c}.tsv"), delimiter="\t")
                          if r["set"] == "all")["median_delta"]) for w in ws for c in chroms}
with open("loco/choice.tsv", "w") as f:
    f.write("held_out\tchosen_weight\tmean_delta_other_two\n")
    for h in chroms:
        other = [c for c in chroms if c != h]
        best = max(ws, key=lambda w: (sum(med[w, c] for c in other), w))
        f.write(f"{h}\t{best}\t{sum(med[best, c] for c in other) / 2:.4f}\n")
PY
  echo "2 loco: wrote loco/choice.tsv"
fi
while IFS=$'\t' read -r h w m; do
  [ "$h" = held_out ] && continue
  [ -s "compare/loco_$h.tsv" ] || cp "loco/k5_w${w}_$h.tsv" "compare/loco_$h.tsv"
done < loco/choice.tsv
# 3. paired tests at fixed weights (three chromosomes)
T=../t410/scores; C=../t409/scores
cmp compare/random_w0.625_vs_control.tsv scores/three/random_w0.625.tsv $C/control/sparse.tsv
cmp compare/random_w0.5_vs_control.tsv scores/three/random_w0.5.tsv $C/control/sparse.tsv
cmp compare/emp_w0.625_vs_control.tsv scores/three/emp_w0.625.tsv $C/control/sparse.tsv
cmp compare/noneigh_w0.625_vs_control.tsv scores/three/noneigh_w0.625.tsv $C/control/sparse.tsv
cmp compare/onto_vs_random_w0.625.tsv $T/k5_w0.625.tsv scores/three/random_w0.625.tsv
cmp compare/onto_vs_random_w0.5.tsv $C/late_ontology/sparse.tsv scores/three/random_w0.5.tsv
cmp compare/emp_vs_random_w0.625.tsv scores/three/emp_w0.625.tsv scores/three/random_w0.625.tsv
cmp compare/onto_vs_noneigh_w0.625.tsv $T/k5_w0.625.tsv scores/three/noneigh_w0.625.tsv
cmp compare/random_vs_noneigh_w0.625.tsv scores/three/random_w0.625.tsv scores/three/noneigh_w0.625.tsv
cmp compare/onto_vs_emp_w0.625.tsv $T/k5_w0.625.tsv scores/three/emp_w0.625.tsv
if [ ! -s MANIFEST.tsv ]; then
  { printf 'path\tbytes\tsha256\twhere\n'
    find . -type f -name '*.tsv' ! -name MANIFEST.tsv | sed 's|^\./||' | LC_ALL=C sort | while read -r f; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"; done
  } > MANIFEST.tsv.tmp && mv MANIFEST.tsv.tmp MANIFEST.tsv; echo "manifest: wrote MANIFEST.tsv"
fi
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue; n=$((n + 1))
  { [ -f "$path" ] && [ "$(sha "$path")" = "$want" ]; } || { echo "MISMATCH $path"; bad=$((bad + 1)); }
done < MANIFEST.tsv
echo "check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
