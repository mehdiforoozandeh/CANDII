#!/bin/bash
# Status of full-scale conversion + QC (F3, F4) on Fir and Nibi: listed / converted / scored / running / failed, and the
# ledger (one row per listed track: d, N, L, decoded/N, time, memory, npz size, source-detection score, background
# ratio, QC verdict under rulings 45 and 49), rewritten to full/ledger.tsv with its summary in full/ledger_summary.json.
#   bash tools/epi4d_build/status_convert_full.sh CODE_COMMIT
C=${1:?code commit deployed under converter/code/}
for CL in fir nibi; do
  [ $CL = fir ] && PY=/scratch/mforooz/epi4d_caonly/venv/bin/python || PY=/scratch/mforooz/epi4d_build/fraglen/venv/bin/python
  ssh -o BatchMode=yes $CL "W=/scratch/mforooz/epi4d_build/converter/full; cd \$W 2>/dev/null || exit 0
echo \"== $CL: listed \$(( \$(cat jobs_all.tsv 2>/dev/null | wc -l) - 1 )), converted \$(ls out/ 2>/dev/null | grep -c '[0-9]\.json\$'), scored \$(ls out/ 2>/dev/null | grep -c qc.json)\"
echo \"jobs: \$(squeue -u \$USER -h -n epi4d_full_conv -t R | wc -l) running, \$(squeue -u \$USER -h -n epi4d_full_conv -t PD | wc -l) pending\"
echo \"failed tasks (sacct, since 2026-12-20): \$(sacct -u \$USER -S 2026-12-20 -X -n -o JobName%20,State | grep epi4d_full_conv | grep -c -E 'FAILED|OUT_OF_ME|TIMEOUT'); no bigWig: \$(grep -l '^no_bw' logs/*.out 2>/dev/null | wc -l)\"
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
[ -s jobs_all.tsv ] && BG_BAND=0,1e18 QC_FAIL_MAX=0.36 $PY ../code/$C/tools/epi4d_build/pilot_report.py \
  jobs_all.tsv out no_control_pairs ledger.tsv ledger_summary.json | grep -E 'tracks_scored|2_qc_fail_share|4_convert|5_npz|decoded'" 2>/dev/null
done
