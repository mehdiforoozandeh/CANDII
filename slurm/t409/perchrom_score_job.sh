#!/bin/bash
# t409 held-out pilot-chromosome check: score one prediction directory on chr1, chr8 and chr21
# separately, so a blend weight picked on two pilot chromosomes can be read on the third.
#   sbatch perchrom_score_job.sh <name> <pred dir>
# Writes $R/check/scores/<name>_<chrom>.tsv.
set -euo pipefail
set +eu; source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; set -eu
export PYTHONUNBUFFERED=1 EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv
source $SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
NAME=$1; P=$2
mkdir -p $R/check/scores
cd $KIT
for C in chr1 chr8 chr21; do
  python -m tools.t409.score3 score-fair --pred $P --cov $R/pred/control/sparse/cov.tsv \
    --cache /scratch/mforooz/t406/entry/val_t401_seed0_sparse/score_cache/validation \
    --tracks $(ls $P/counts | sed 's/[.]h5$//') --chroms $C --out $R/check/scores/${NAME}_$C.tsv
done
