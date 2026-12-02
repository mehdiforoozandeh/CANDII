#!/bin/bash
# ENCSR806XIU density check (crux task t400, the store-row check). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists; MANIFEST.tsv is re-checked every run.
# Frozen once a finding cites it; a redo is a new folder. REPORT.md is hand-written.
#
# Steps (writes only in this folder; on Fir only under /scratch/mforooz/t400/rowcheck):
#   1. means     out/chrom_means.txt   per-chromosome mean count of every ENCSR806XIU row and the
#                                      control's replicate rows, overlap store and extension store
#   2. cut       out/br1_cut.txt       where br1's depth stops, 1 Mb windows, br1 against br2
#   3. prov      out/br1_provenance.json  the br1 overlap-store provenance (truncation record)
#   4. portal    out/portal_fastqs.json   ENCODE portal metadata of the four FASTQs
#   5. manifest  MANIFEST.tsv
# Fir python: candi_venv (h5py). ssh exit 255 means the tunnel is down: `hpc up fir`, rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
SSH=(ssh -o BatchMode=yes fir)
R=/scratch/mforooz/t400/rowcheck
P=/project/6014832/mforooz/EpiDenoise/candi_venv/bin/python
M=/scratch/mforooz/onion/measurements
E=/scratch/mforooz/onion/measurements_ext
clean() { grep -v -e nodejs -e '^---' -e 'module(s)' -e deprecated -e recommend -e 'at your own' -e '^$' || true; }
stage() { "${SSH[@]}" "mkdir -p $R"; scp -q -o BatchMode=yes scripts/chrom_means.py scripts/cut.py fir:$R/; }

if [ ! -s out/chrom_means.txt ]; then
  stage
  rows=""
  for a in br1.uniform.base br2.uniform.base pooled.uniform.base pooled.uniform.crop36 \
           pooled.uniform.crop50 pooled.uniform.depth0.125 pooled.uniform.depth0.25 \
           pooled.uniform.depth0.50 pooled.uniform.mapq0 pooled.uniform.nodedup pooled.uniform.se; do
    rows="$rows $M/ENCSR806XIU.$a/counts.h5"
  done
  rows="$rows $M/ENCSR806XIU.pooled.uniform.base/pr1.h5 $M/ENCSR806XIU.pooled.uniform.base/pr2.h5"
  for a in br1 br2 pooled; do rows="$rows $M/ENCSR720GSE.$a.uniform.base/counts.h5"; done
  rows="$rows $E/ENCSR806XIU.br1.uniform.base/counts.h5 $E/ENCSR806XIU.pooled.uniform.base/counts.h5"
  "${SSH[@]}" "$P $R/chrom_means.py $rows" 2>&1 | clean > out/chrom_means.txt
fi
if [ ! -s out/br1_cut.txt ]; then
  stage
  "${SSH[@]}" "$P $R/cut.py $M/ENCSR806XIU.br1.uniform.base/counts.h5 $M/ENCSR806XIU.br2.uniform.base/counts.h5" 2>&1 | clean > out/br1_cut.txt
fi
if [ ! -s out/br1_provenance.json ]; then
  "${SSH[@]}" "cat $M/ENCSR806XIU.br1.uniform.base/provenance.json" 2>&1 | clean > out/br1_provenance.json
fi
if [ ! -s out/portal_fastqs.json ]; then
  python3 -I scripts/portal.py > out/portal_fastqs.json
fi
if [ ! -s MANIFEST.tsv ]; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in out/*; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
  } > MANIFEST.tsv
fi
bad=0
while IFS=$'\t' read -r p n h w; do
  [ "$w" = git ] || continue
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p"; bad=1; }
done < <(tail -n +2 MANIFEST.tsv)
exit $bad
