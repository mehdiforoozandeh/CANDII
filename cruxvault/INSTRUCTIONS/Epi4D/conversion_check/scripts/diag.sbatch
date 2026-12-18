#!/bin/bash
#SBATCH -A compbio-lab
#SBATCH -J epi4d_diag
#SBATCH -c 2
#SBATCH --mem=60G
#SBATCH -t 4:00:00
#SBATCH -o /project/compbio-lab/mfa76/epi4d_conversion/logs/diag_%A_%a.out
# Diagnosis tracks (diag_pair.py) and their metrics (metrics.py) for one pair per array task.
# env: JOBS = file of lines "<pairs tsv> <enc_fraglen tsv> <srx>"; TAG (default diag); CHROMS.
set -euo pipefail
W=/project/compbio-lab/mfa76/epi4d_conversion
PY=/project/compbio-lab/mfa76/envs/epi4d_conv/bin/python
TAG=${TAG:-diag}; CHROMS=${CHROMS:-chr1,chr8,chr21}
read -r PAIRS ENCFL SRX < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$JOBS")
echo "start $(date) $(hostname) srx=$SRX tag=$TAG"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2
mkdir -p $W/diag
[ -s $W/diag/$SRX.$TAG.npz ] || $PY $W/code/diag_pair.py --pair-tsv $PAIRS --srx $SRX --data $W/data --out $W/diag --enc-fraglen $ENCFL --chroms $CHROMS --tag $TAG
[ -s $W/diag/$SRX.$TAG.metrics.tsv ] || $PY $W/code/metrics.py $W/diag/$SRX.$TAG.npz --ref-dir $W/data/ref --out $W/diag/$SRX.$TAG.metrics.tsv
echo "end $(date)"
