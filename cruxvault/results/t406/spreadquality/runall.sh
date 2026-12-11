#!/bin/bash
# Spread ratio vs truth enrichment quality on validation (no compute). bash runall.sh; skip-if-exists.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
ids() { cut -f9 ../recipe/cov_$1_requested.tsv | grep -v measurement_id | sed -E 's/\.(pooled|br[0-9]+)\.uniform\.base//' | sort -u | paste -sd'|' -; }
[ -s r_sparse.tsv ] || ssh -o BatchMode=yes fir "grep -E '^($(ids sparse))\.br[0-9]+\.uniform\.base' /project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv | cut -f1,6,17,33-38" > r_sparse.tsv
[ -s r_pefold.tsv ] || ssh -o BatchMode=yes fir "grep -E '^($(ids pefold))\.br[0-9]+\.uniform\.base' /scratch/mforooz/t406/pefold/tables/eic_v1_3_2_pf0/measurements.tsv | cut -f1,6,17,33-38" > r_pefold.tsv
[ -s stats.tsv ] || "$PY" analyze.py
[ -s MANIFEST.tsv ] || shasum -a 256 r_sparse.tsv r_pefold.tsv spread_quality.tsv stats.tsv | awk '{print $2"\t"$1}' > MANIFEST.tsv
