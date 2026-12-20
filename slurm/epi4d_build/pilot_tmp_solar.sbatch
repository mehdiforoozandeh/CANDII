#!/bin/bash
#SBATCH --job-name=epi4d_pilot_conv
#SBATCH --cpus-per-task=2
#SBATCH --mem=16000M
#SBATCH --time=2:00:00
#SBATCH --requeue
# Solar pilot rerun while /project/compbio-lab refuses writes ("Disk quota exceeded", 2026-12-20 22:11 UTC):
# runs pilot_convert.sbatch unchanged with its work folder W on node-local /tmp, then copies the two small json
# sidecars of the track to H (shared /home) and removes its own transient /tmp files.
# Env: CODE (pilot code commit dir), LIST (pilot_jobs_solar.txt), H (json destination), PY, REF, MIRROR.
exec 2>&1
set -uo pipefail
SRX=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST" | cut -d' ' -f1)
export W=/tmp/mfa76_epi4d_pilot_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} E4_CLUSTER=solar
mkdir -p $W/pilot/out $H
# a track whose bigWig sits only in the old pilot bw folder (read-only now) is read from there
[ -s $MIRROR/$SRX.bw ] || { [ -s /project/compbio-lab/mfa76/epi4d_build/converter/pilot/bw/$SRX.bw ] && \
  mkdir -p $W/mirror && ln -sf /project/compbio-lab/mfa76/epi4d_build/converter/pilot/bw/$SRX.bw $W/mirror/$SRX.bw && export MIRROR=$W/mirror; }
bash $CODE/slurm/epi4d_build/pilot_convert.sbatch; rc=$?
cp $W/pilot/out/$SRX.json $W/pilot/out/$SRX.qc.json $H/ 2>/dev/null
grep -h -E "Maximum resident|Elapsed" $W/pilot/out/$SRX.*.time > $H/$SRX.time.txt 2>/dev/null
rm -rf $W
exit $rc
