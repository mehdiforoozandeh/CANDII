#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fresh2
#SBATCH --cpus-per-task=30
#SBATCH --mem=120000M
#SBATCH --time=6:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_fresh2/logs/pair_%A_%a.out
# FRESH2.md. Copy of fresh_pair.sbatch with the revised recipe (METHODS.md section 3, revision of 2026-12-18): the
# decoder span of track 2 and track 3 by the read-count knee (--knee-span), the near-repeat mask, d per experiment
# from the d table. One pair per array task, genome-wide. Side kinds as in FRESH.md. 30 CPUs carry the memory
# (peak 86 to 96 GB in jobs 11434784 and 11457837; Fir: 4000 MB per core).
# env: JOBS = file of lines "<pairs tsv> <enc_fraglen tsv or -> <srx> <data dir with bam/ and bw/> <d table>"; TAG; OUT
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
C=$SCRATCH/epi4d_caonly; F2=$SCRATCH/epi4d_fresh2; PY=$C/venv/bin/python
TAG=${TAG:?}; OUT=${OUT:?}; MASKDIR=$C/mapq/masks_final
CHROMS=$(echo chr{1..22} chrX | tr ' ' ,)
read -r P ENCFL SRX DATA DTABLE < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$JOBS")
echo "start $(date) $(hostname) task=$SLURM_ARRAY_TASK_ID srx=$SRX tag=$TAG data=$DATA dtable=$DTABLE"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2 NUMBA_CACHE_DIR=$F2/tmp/numba
mkdir -p $OUT
EF=""; [ "$ENCFL" != "-" ] && EF="--enc-fraglen $ENCFL"
[ -s $OUT/$SRX.$TAG.npz ] || [ -s $OUT/$SRX.$TAG.metrics.tsv ] || \
$PY $F2/code/build_pair.py --pair-tsv $P --srx $SRX --data $DATA --out $OUT --chroms $CHROMS --tag $TAG $EF \
    --assay-fraglen $C/work/enc_fraglen_by_target.tsv --no-est --variants center,random,localp1 \
    --mapq-mask-dir $MASKDIR --d-table $DTABLE --knee-span
[ -s $OUT/$SRX.$TAG.metrics.tsv ] || $PY $F2/code/metrics.py $OUT/$SRX.$TAG.npz --ref-dir $C/data/ref --out $OUT/$SRX.$TAG.metrics.tsv
[ -s $OUT/$SRX.$TAG.metrics.tsv ] && rm -f $OUT/$SRX.$TAG.npz
echo "end $(date)"
