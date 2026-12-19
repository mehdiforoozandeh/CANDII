#!/bin/bash
# Fetch the small result files from Fir and build the tables. Run from this folder after the scoring
# array finished (proof: 43 files in /scratch/mforooz/t434/leads/xcell-stats/score).
set -euo pipefail
cd "$(dirname "$0")"
R=fir:/scratch/mforooz/t434/leads/xcell-stats
mkdir -p score
rsync -a -e 'ssh -o BatchMode=yes' "$R/score/*.json" score/
for V in meanstd medianiqr; do
  rsync -a -e 'ssh -o BatchMode=yes' "$R/runs/base_mm_nd_xstats_$V/seed0/run.json" "run_$V.json"
done
/Users/mforooz/miniforge3/envs/candii/bin/python analyze.py
