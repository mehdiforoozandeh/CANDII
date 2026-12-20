#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_srcdet_build
#SBATCH --cpus-per-task=30
#SBATCH --mem=120000M
#SBATCH --time=4:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_srcdet/logs/build_%A_%a.out
# SOURCE_DETECTION.md. Rebuild of the per-pair track arrays with the final recipe (METHODS.md section 3, revision of
# 2026-12-18), because fresh2_pair.sbatch deleted every npz after scoring. The build command is the one of
# fresh2_pair.sbatch, unchanged (same options, so the same seeds). Only the 5 tracks the source-detection test uses
# are kept: ref, h1, h2, t2_localp1_assay, t3_localp1_assay (raw integer recipe output, no depth scaling).
# env: JOBS = file of lines "<pairs tsv> <enc_fraglen tsv or -> <srx> <data dir> <d table>"
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
C=$SCRATCH/epi4d_caonly; F2=$SCRATCH/epi4d_fresh2; S=$SCRATCH/epi4d_srcdet; PY=$C/venv/bin/python
MASKDIR=$C/mapq/masks_final; OUT=$S/full; KEEP=$S/npz; TAG=srcdet
CHROMS=$(echo chr{1..22} chrX | tr ' ' ,)
read -r P ENCFL SRX DATA DTABLE < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$JOBS")
echo "start $(date) $(hostname) task=$SLURM_ARRAY_TASK_ID srx=$SRX data=$DATA dtable=$DTABLE"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2 NUMBA_CACHE_DIR=$S/tmp/numba
mkdir -p $OUT $KEEP
EF=""; [ "$ENCFL" != "-" ] && EF="--enc-fraglen $ENCFL"
[ -s $KEEP/$SRX.npz ] || [ -s $OUT/$SRX.$TAG.npz ] || \
$PY $F2/code/build_pair.py --pair-tsv $P --srx $SRX --data $DATA --out $OUT --chroms $CHROMS --tag $TAG $EF \
    --assay-fraglen $C/work/enc_fraglen_by_target.tsv --no-est --variants center,random,localp1 \
    --mapq-mask-dir $MASKDIR --d-table $DTABLE --knee-span
[ -s $KEEP/$SRX.npz ] || $PY - "$OUT/$SRX.$TAG.npz" "$KEEP/$SRX.npz" <<'EOF'
import sys, numpy as np
z = np.load(sys.argv[1]); keep = ("ref", "h1", "h2", "t2_localp1_assay", "t3_localp1_assay")
np.savez(sys.argv[2], **{k: z[k] for k in z.files if k.split("|")[0] in keep})
EOF
[ -s $KEEP/$SRX.npz ] && cp $OUT/$SRX.$TAG.json $KEEP/$SRX.json && rm -f $OUT/$SRX.$TAG.npz
echo "end $(date)"
