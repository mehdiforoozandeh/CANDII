#!/bin/bash
# Fetch the step 2 rows from Fir (small tables only) and build the tables. Run from this folder.
set -euo pipefail
cd "$(dirname "$0")"
R=fir:/scratch/mforooz/t434/leads/masking
mkdir -p wscore_base wscore_arm
rsync -a -e 'ssh -o BatchMode=yes' "$R/wscore_base/*.tsv" wscore_base/
rsync -a -e 'ssh -o BatchMode=yes' "$R/wscore_arm/*.tsv" wscore_arm/
rsync -a -e 'ssh -o BatchMode=yes' "$R/runs/base_mm_nd_leave_one/seed0/run.json" run_leave_one_s0.json
/Users/mforooz/miniforge3/envs/candii/bin/python step2_analyze.py
