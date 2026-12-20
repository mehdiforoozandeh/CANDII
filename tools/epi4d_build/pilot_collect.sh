#!/bin/bash
# After the pilot arrays finish: copy the Solar sidecars (json only, small) to Fir and write the pilot report table
# and the five stop-rule values (BUILD_PLAN.md section 9).   bash tools/epi4d_build/pilot_collect.sh <commit>
set -euo pipefail
C=${1:?commit}
F=/scratch/mforooz/epi4d_build/converter; S=/project/compbio-lab/mfa76/epi4d_build/converter
ssh -o BatchMode=yes solar "cd $S/pilot/out && tar -cf - *.json" | ssh -o BatchMode=yes fir "mkdir -p $F/pilot/out_solar && tar -C $F/pilot/out_solar -xf -" 2>/dev/null
ssh -o BatchMode=yes fir "module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1; cd $F && \
  (echo 'srx	pass'; for f in control/*.json; do python3 -c 'import json,sys;o=json.load(open(sys.argv[1]));print(o[\"srx\"], int(o[\"pass\"]), sep=\"\t\")' \$f; done) > pilot/control_pairs.tsv && \
  /scratch/mforooz/epi4d_caonly/venv/bin/python code/$C/tools/epi4d_build/pilot_report.py pilot/pilot_jobs_all.tsv pilot/out,pilot/out_solar \
  pilot/control_pairs.tsv pilot/pilot_report.tsv pilot/pilot_summary.json" 2>/dev/null
