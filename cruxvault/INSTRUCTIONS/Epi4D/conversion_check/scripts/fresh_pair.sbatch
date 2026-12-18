#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fresh
#SBATCH --cpus-per-task=40
#SBATCH --mem=160000M
#SBATCH --time=6:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_fresh/logs/pair_%A_%a.out
# FRESH.md. One pair per array task, genome-wide, with the combined recipe (METHODS.md section 3): the near-repeat
# mask (masks_final: gap 6 for K = 36, 50; gap 12 for K = 75, 100) and d per experiment from DTABLE
# (fresh_dtable.py). Track kinds: assay = the recipe d; oracle = the reference's own d; model and median = the
# side rows (localp1 only). Otherwise the build options of the development genome run (--no-est
# --variants center,random,localp1). 40 CPUs only carry the memory (Fir: 4000 MB per core).
# env: JOBS = file of lines "<pairs tsv> <enc_fraglen tsv or -> <srx>"; TAG; DTABLE; DATA (dir with bam/ and bw/)
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
C=$SCRATCH/epi4d_caonly; F=$SCRATCH/epi4d_fresh; PY=$C/venv/bin/python
TAG=${TAG:?}; DTABLE=${DTABLE:?}; DATA=${DATA:?}; MASKDIR=$C/mapq/masks_final
CHROMS=$(echo chr{1..22} chrX | tr ' ' ,)
read -r P ENCFL SRX < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$JOBS")
echo "start $(date) $(hostname) task=$SLURM_ARRAY_TASK_ID srx=$SRX tag=$TAG dtable=$DTABLE"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2 NUMBA_CACHE_DIR=$F/tmp/numba
EF=""; [ "$ENCFL" != "-" ] && EF="--enc-fraglen $ENCFL"
[ -s $F/out/$SRX.$TAG.npz ] || [ -s $F/out/$SRX.$TAG.metrics.tsv ] || \
$PY $F/code/build_pair.py --pair-tsv $P --srx $SRX --data $DATA --out $F/out --chroms $CHROMS --tag $TAG $EF \
    --assay-fraglen $C/work/enc_fraglen_by_target.tsv --no-est --variants center,random,localp1 \
    --mapq-mask-dir $MASKDIR --d-table $DTABLE
[ -s $F/out/$SRX.$TAG.metrics.tsv ] || $PY $F/code/metrics.py $F/out/$SRX.$TAG.npz --ref-dir $C/data/ref --out $F/out/$SRX.$TAG.metrics.tsv
# the npz (about 1 GB per pair) is not kept once its metrics exist
[ -s $F/out/$SRX.$TAG.metrics.tsv ] && rm -f $F/out/$SRX.$TAG.npz
echo "end $(date)"
