#!/bin/bash
# t409 cross-cell-type context for miniCANDI: first pass (chr1, chr8, chr21; EIC-fair protocol;
# validation board only). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists; a rerun of
# the finished folder only checks MANIFEST.tsv.
#
# Steps:
#   1. ontology  ontology.tsv missing -> tools/t409/neighbors.py ontology on cell_ontology.tsv
#                (cell_ontology.tsv itself was read from the ENCODE portal on 2026-12-08 and is an
#                input, kept here)
#   2. scores    scores/<arm>/<set>.tsv missing -> pull from Fir /scratch/mforooz/t409/scores (the
#                jobs are slurm/t409/submit_first_pass.sh, submit_late.sh, and the reruns logged in
#                DECISIONS.md and /scratch/mforooz/t409/JOBS.tsv)
#   3. compare   compare/<arm>_<set>.tsv missing -> tools/t409/score3.py compare against the seed-0
#                control on the targets both cover (paired bootstrap 95% interval of the median
#                per-target delta); control_s1 against control is the seed noise floor
#   4. manifest  MANIFEST.tsv missing -> hash every .tsv and .txt output
#   5. check     always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# Bulk predictions stay on Fir /scratch/mforooz/t409/pred (PI rule: reproducible bulk on scratch).
# ssh exit 69 or 255 means the tunnel is down: run `hpc up fir`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
[ -x "$PY" ] || PY=python3
export PYTHONPATH="$REPO/src:$REPO"
INDEX="$REPO/cruxvault/results/t406/tracks.tsv"
ARMS_BOTH=(control early_emp early_onto mid_emp mid_onto)
ARMS_SPARSE=(control_s1 late_empirical late_ontology)

sha() {
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. ontology
if [ ! -s ontology.tsv ]; then
  "$PY" -m tools.t409.neighbors ontology --cells cell_ontology.tsv --out ontology.tsv
  echo "1 ontology: wrote ontology.tsv"
fi

# 2. scores
pull() {
  [ -s "scores/$1/$2.tsv" ] && return 0
  mkdir -p "scores/$1"
  rsync -a -e 'ssh -o BatchMode=yes' "fir:/scratch/mforooz/t409/scores/$1/$2.tsv" "scores/$1/$2.tsv"
  echo "2 scores: pulled $1/$2.tsv"
}
for a in "${ARMS_BOTH[@]}"; do pull "$a" sparse; pull "$a" dense; done
for a in "${ARMS_SPARSE[@]}"; do pull "$a" sparse; done

# 3. compare
mkdir -p compare
cmp_one() {  # arm set
  local out="compare/$1_$2.tsv"
  [ -s "$out" ] && return 0
  local ctl="scores/control/$2.tsv" tmp
  tmp=$(mktemp)
  awk -F'\t' 'NR==FNR{if(FNR>1)keep[$1]=1; next} FNR==1||($1 in keep)' "scores/$1/$2.tsv" "$ctl" > "$tmp"
  "$PY" -m tools.t409.score3 compare --arm "scores/$1/$2.tsv" --control "$tmp" --index "$INDEX" \
    --out "$out" >/dev/null
  rm -f "$tmp"
  echo "3 compare: wrote $out"
}
for a in "${ARMS_BOTH[@]:1}"; do cmp_one "$a" sparse; cmp_one "$a" dense; done
for a in "${ARMS_SPARSE[@]}"; do cmp_one "$a" sparse; done

# 4. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    find . -type f \( -name '*.tsv' -o -name '*.txt' \) ! -name MANIFEST.tsv ! -name '*.tmp' \
      | sed 's|^\./||' | LC_ALL=C sort | while read -r f; do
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
  if [ ! -f "$path" ] || [ "$(sha "$path")" != "$want" ]; then
    echo "MISMATCH $path"; bad=$((bad + 1))
  fi
done < MANIFEST.tsv
echo "check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
