#!/bin/bash
# Status of the converter route (D1 gate, CP1b, QC freeze, control pairs, pilot) on Fir and Solar: done / failed / running.
#   bash tools/epi4d_build/status_converter.sh
F=/scratch/mforooz/epi4d_build/converter; S=/project/compbio-lab/mfa76/epi4d_build/converter
ssh -o BatchMode=yes fir "cd $F 2>/dev/null || exit 0
echo '== Fir'
echo \"D1 gate: \$(grep -l '\"pass\": true' gate/*.gate.json 2>/dev/null | wc -l) pass, \$(grep -l '\"pass\": false' gate/*.gate.json 2>/dev/null | wc -l) fail (of 15)\"
echo \"QC freeze stats: \$(ls qcfreeze/*.json 2>/dev/null | wc -l) of 60; frozen tables: \$(ls /scratch/mforooz/epi4d_build/ref/qc/qc_thresholds.json 2>/dev/null | wc -l)\"
echo \"control pairs scored: \$(ls control/*.json 2>/dev/null | wc -l) of 10, pass: \$(grep -l '\"pass\": true' control/*.json 2>/dev/null | wc -l)\"
echo \"pilot (Fir): converted \$(ls pilot/out/*.json 2>/dev/null | grep -v qc.json | wc -l), scored \$(ls pilot/out/*.qc.json 2>/dev/null | wc -l), listed \$(cat pilot/pilot_jobs_fir.txt 2>/dev/null | wc -l)\"
echo \"jobs: \$(squeue -u \$USER -h -n epi4d_conv_gate,epi4d_qc_freeze,epi4d_ctrl_rule,epi4d_ctrlpair,epi4d_pilot_conv -t R | wc -l) running, \$(squeue -u \$USER -h -n epi4d_conv_gate,epi4d_qc_freeze,epi4d_ctrl_rule,epi4d_ctrlpair,epi4d_pilot_conv -t PD | wc -l) pending\"
echo \"failed (sacct, today): \$(sacct -u \$USER -S today -X -n -o JobName%20,State | grep -E 'epi4d_(conv_gate|qc_freeze|ctrl|pilot_conv)' | grep -c -E 'FAILED|OUT_OF_ME|TIMEOUT')\"" 2>/dev/null
ssh -o BatchMode=yes solar "cd $S 2>/dev/null || exit 0
echo '== Solar'
echo \"CP1b converted: \$(ls cp1b/*.hashes.tsv 2>/dev/null | wc -l) of 5\"
echo \"pilot (Solar): converted \$(ls pilot/out/*.json 2>/dev/null | grep -v qc.json | wc -l), scored \$(ls pilot/out/*.qc.json 2>/dev/null | wc -l), listed \$(cat pilot/pilot_jobs_solar.txt 2>/dev/null | wc -l)\"
echo \"jobs: \$(squeue -u \$USER -h -n epi4d_cp1b,epi4d_pilot_conv -t R | wc -l) running, \$(squeue -u \$USER -h -n epi4d_cp1b,epi4d_pilot_conv -t PD | wc -l) pending\""
