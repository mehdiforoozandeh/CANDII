#!/bin/bash
# Launch pilot step P from the laptop (BUILD_PLAN.md section 9): prep on the Fir login node (d table, route C
# fallback, v2 log check), copy the Solar job list (small text) to Solar, submit the two conversion arrays.
#   bash tools/epi4d_build/pilot_launch.sh <code commit pushed to both clusters under .../converter/code/<commit>>
set -euo pipefail
C=${1:?commit}
F=/scratch/mforooz/epi4d_build/converter; S=/project/compbio-lab/mfa76/epi4d_build/converter
ssh -o BatchMode=yes fir "module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1; cd $F && /scratch/mforooz/epi4d_caonly/venv/bin/python \
  code/$C/tools/epi4d_build/pilot_prep.py code/$C/configs/epi4d_build/pilot_draw.tsv lists/build_list_chipatlas_e2800add.tsv pilot \
  --d-table /scratch/mforooz/epi4d_build/fraglen/d_table.tsv" 2>/dev/null
ssh -o BatchMode=yes solar "mkdir -p $S/pilot"
for f in pilot_jobs_solar.txt pilot_jobs_all.tsv; do
  ssh -o BatchMode=yes fir "cat $F/pilot/$f" 2>/dev/null | ssh -o BatchMode=yes solar "cat > $S/pilot/$f"; done
echo "Fir array: $(ssh -o BatchMode=yes fir "bash $F/code/$C/tools/epi4d_build/pilot_submit.sh fir $F/code/$C 45" 2>/dev/null | tail -1)"
echo "Solar array: $(ssh -o BatchMode=yes solar "bash $S/code/$C/tools/epi4d_build/pilot_submit.sh solar $S/code/$C 45" | tail -1)"
