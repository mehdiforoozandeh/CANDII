#!/bin/bash
# Copy the step F2 d table to Fir and Solar (Nibi compute and login nodes cannot reach Fir or Solar by SSH; the
# table is under 1 MB, so it passes through this laptop). Run it once an hour, or on demand. Since 2026-12-20 a
# second worker pool runs on Fir (split_fir.py): its partial table goes to Nibi tables/d_table_fir.tsv, where the
# Nibi controller merges it, and the merge of both partial tables made here goes to Fir and Solar.
set -euo pipefail
T=$(mktemp -d); trap 'rm -rf $T' EXIT
B=/scratch/mforooz/epi4d_build/fraglen
rsync -a -e 'ssh -o BatchMode=yes' nibi:$B/tables/d_table_nibi.tsv $T/
if rsync -a -e 'ssh -o BatchMode=yes' fir:$B/tables/d_table_fir.tsv $T/ 2>/dev/null; then
  rsync -a -e 'ssh -o BatchMode=yes' $T/d_table_fir.tsv nibi:$B/tables/d_table_fir.tsv
fi
awk -F'\t' 'FNR == 1 {if (NR == 1) print; next} !($1 in s) {s[$1] = 1; print}' $T/d_table_nibi.tsv $(ls $T/d_table_fir.tsv 2>/dev/null) > $T/d_table.tsv
rsync -a -e 'ssh -o BatchMode=yes' $T/d_table.tsv fir:$B/d_table.tsv
ssh -o BatchMode=yes solar 'mkdir -p /project/compbio-lab/mfa76/epi4d_build/fraglen'
rsync -a -e 'ssh -o BatchMode=yes' $T/d_table.tsv solar:/project/compbio-lab/mfa76/epi4d_build/fraglen/d_table.tsv
echo "copied $(($(wc -l < $T/d_table.tsv) - 1)) rows (Nibi $(($(wc -l < $T/d_table_nibi.tsv) - 1)), Fir $(($(wc -l < $T/d_table_fir.tsv 2>/dev/null || echo 1) - 1))) to Fir and Solar at $(date -u +%FT%TZ)"
