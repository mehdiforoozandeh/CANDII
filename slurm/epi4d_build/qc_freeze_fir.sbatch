#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_qc_freeze
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000M
#SBATCH --time=1:00:00
#SBATCH --gres=none
#SBATCH --requeue
#SBATCH --output=/scratch/mforooz/epi4d_build/converter/logs/qcfreeze_%A_%a.out
# Step D3: background statistics and source-detection score of the calibration tracks (reference tracks of all
# calibration pairs; track 3 of the 22 main pairs), for the frozen QC tables. Read-only on the epi4d_* folders.
# env: CODE, LIST (lines: npz key L assay srx tag enc_bam)
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
PY=/scratch/mforooz/epi4d_caonly/venv/bin/python
W=/scratch/mforooz/epi4d_build/converter; REF=/scratch/mforooz/epi4d_build/ref
read -r NPZ KEY L ASSAY SRX TAG EB < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST")
export OMP_NUM_THREADS=8 PYTHONUNBUFFERED=1
mkdir -p $W/qcfreeze
echo "start $(date) $(hostname) $SRX $KEY $TAG"
/usr/bin/time -v $PY $CODE/tools/epi4d_build/qc.py stats $NPZ --key $KEY --L $L --assay $ASSAY --ref-dir $REF/qc \
    --mask-dir $REF/masks --out $W/qcfreeze/$SRX.$TAG.json 2> $W/qcfreeze/$SRX.$TAG.time
grep -E "Maximum resident|Elapsed" $W/qcfreeze/$SRX.$TAG.time
echo "end $(date)"
