#!/bin/bash
# Copy the step F2 d table from Nibi to Fir and Solar (Nibi compute and login nodes cannot reach Fir or Solar by
# SSH; the table is under 1 MB, so it passes through this laptop). Run it once an hour, or on demand.
set -euo pipefail
T=$(mktemp -d); trap 'rm -rf $T' EXIT
rsync -a -e 'ssh -o BatchMode=yes' nibi:/scratch/mforooz/epi4d_build/fraglen/tables/d_table.tsv $T/
ssh -o BatchMode=yes fir 'mkdir -p /scratch/mforooz/epi4d_build/fraglen' >/dev/null 2>&1
rsync -a -e 'ssh -o BatchMode=yes' $T/d_table.tsv fir:/scratch/mforooz/epi4d_build/fraglen/d_table.tsv 2>/dev/null
ssh -o BatchMode=yes solar 'mkdir -p /project/compbio-lab/mfa76/epi4d_build/fraglen'
rsync -a -e 'ssh -o BatchMode=yes' $T/d_table.tsv solar:/project/compbio-lab/mfa76/epi4d_build/fraglen/d_table.tsv
echo "copied $(($(wc -l < $T/d_table.tsv) - 1)) rows to Fir and Solar at $(date -u +%FT%TZ)"
