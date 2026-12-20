#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fix
#SBATCH --cpus-per-task=30
#SBATCH --mem=120000M
#SBATCH --time=6:00:00
#SBATCH --output=/scratch/mforooz/epi4d_caonly/logs/fix_%A_%a.out
# One pair per array task, genome-wide, with the revised recipe (METHODS.md section 3): the low-MAPQ mask and
# the per-experiment fragment length. Same build options as the development genome run otherwise
# (--no-est --variants center,random,localp1). 30 CPUs only carry the memory (Fir: 4000 MB per core).
# env: JOBS = file of lines "<pairs tsv> <enc_fraglen tsv or -> <srx>"; TAG; FLMODEL (1 = per-experiment d from
# fraglen_model.tsv, 0 = the previous target median; default 0); MASKDIR (default $W/mapq/masks_final: gap 6 for K = 36, 50; gap 12 for K = 75, 100).
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
W=$SCRATCH/epi4d_caonly; PY=$W/venv/bin/python; TAG=${TAG:?}; FLMODEL=${FLMODEL:-0}; MASKDIR=${MASKDIR:-$W/mapq/masks_final}
FL=""; [ "$FLMODEL" = 1 ] && FL="--fraglen-model $W/work/fraglen_model.tsv --peaks $W/data/peaks"
CHROMS=$(echo chr{1..22} chrX | tr ' ' ,)
read -r P ENCFL SRX < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$JOBS")
echo "start $(date) $(hostname) task=$SLURM_ARRAY_TASK_ID srx=$SRX tag=$TAG"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2
EF=""; [ "$ENCFL" != "-" ] && EF="--enc-fraglen $ENCFL"
[ -s $W/out/$SRX.$TAG.npz ] || [ -s $W/out/$SRX.$TAG.metrics.tsv ] || \
$PY $W/code/build_pair.py --pair-tsv $P --srx $SRX --data $W/data --out $W/out --chroms $CHROMS --tag $TAG $EF \
    --assay-fraglen $W/work/enc_fraglen_by_target.tsv --no-est --variants center,random,localp1 \
    $FL --mapq-mask-dir $MASKDIR
[ -s $W/out/$SRX.$TAG.metrics.tsv ] || $PY $W/code/metrics.py $W/out/$SRX.$TAG.npz --ref-dir $W/data/ref --out $W/out/$SRX.$TAG.metrics.tsv
echo "end $(date)"
