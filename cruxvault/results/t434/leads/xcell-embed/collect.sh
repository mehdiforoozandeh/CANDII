#!/bin/bash
# Fetch the small result files from Fir and build the tables. Run from this folder after the
# scoring array finished (proof: 43 files in /scratch/mforooz/t434/leads/xcell-embed/score).
set -euo pipefail
cd "$(dirname "$0")"
R=fir:/scratch/mforooz/t434/leads/xcell-embed
mkdir -p score
rsync -a -e 'ssh -o BatchMode=yes' "$R/score/*.json" score/
rsync -a -e 'ssh -o BatchMode=yes' "$R/runs/base_mm_nd_cellemb/seed0/run.json" run_cellemb_s0.json
rsync -a -e 'ssh -o BatchMode=yes' "$R/audit_runs.json" audit_runs.json || true
rsync -a -e 'ssh -o BatchMode=yes' "$R/smoke/smoke_check.json" smoke_check.json
/Users/mforooz/miniforge3/envs/candii/bin/python analyze.py
