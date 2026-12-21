#!/bin/bash
# Fetch the small evidence of the no-neighbor lead from Fir (scores, smoke check, fit rows, run records).
set -euo pipefail
cd "$(dirname "$0")"
W=fir:/scratch/mforooz/t434/next/noneighbour
R="rsync -a -e 'ssh -o BatchMode=yes'"
mkdir -p score smoke ridge_rows runs
eval $R "'$W/score/*.json'" score/ || true
eval $R "'$W/smoke/smoke_check.json'" smoke/ || true
for m in shipped top5 all; do mkdir -p ridge_rows/$m; eval $R "'$W/ridge/$m/rows/'" ridge_rows/$m/ || true; done
for a in lxs lossbal lxsbal; do for s in 0 1 2; do
  eval $R "'$W/runs/$a/seed$s/run.json'" runs/${a}_s$s.run.json 2>/dev/null || true
done; done
ls score | wc -l
