#!/bin/bash
#SBATCH -A compbio-lab
#SBATCH -J epi4d_pair
#SBATCH -c 2
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH -o /project/compbio-lab/mfa76/epi4d_conversion/logs/pair_%A_%a.out
# One development pair per array task: build every track (build_pair.py), then score it (metrics.py).
# env: TAG (pilot|genome), CHROMS (comma list), PAIRS (tsv). Skip-if-exists in both steps.
set -euo pipefail
W=/project/compbio-lab/mfa76/epi4d_conversion
PY=/project/compbio-lab/mfa76/envs/epi4d_conv/bin/python
PAIRS=${PAIRS:-$W/work/dev_pairs.tsv}; TAG=${TAG:-pilot}; CHROMS=${CHROMS:-chr1,chr8,chr21}
ENCFL=${ENCFL:-$W/work/enc_fraglen_dev.tsv}   # ENCODE's own d of each reference BAM (encode_fraglen.py pairs)
SRX=$(awk -F'\t' -v i=$((SLURM_ARRAY_TASK_ID+2)) 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR==i{print $h["srx"]}' "$PAIRS")
echo "start $(date) $(hostname) task=$SLURM_ARRAY_TASK_ID srx=$SRX tag=$TAG"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2
$PY $W/code/build_pair.py --pair-tsv $PAIRS --srx $SRX --data $W/data --out $W/out --chroms $CHROMS --tag $TAG --enc-fraglen $ENCFL --assay-fraglen $W/work/enc_fraglen_by_target.tsv ${EXTRA:-}
[ -s $W/out/$SRX.$TAG.metrics.tsv ] || $PY $W/code/metrics.py $W/out/$SRX.$TAG.npz --ref-dir $W/data/ref --out $W/out/$SRX.$TAG.metrics.tsv
echo "end $(date)"
