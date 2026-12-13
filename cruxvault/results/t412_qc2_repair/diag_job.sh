#!/bin/bash
#SBATCH --job-name=t412-qc2r-diag
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=/project/compbio-lab/mfa76/slurm-logs/%x-%j.out
# C13r diagnosis on training CV folds only: sbatch diag_job.sh (from $CODE)
set -euo pipefail
CODE=/project/compbio-lab/mfa76/t412/code_v6_C13r
D=/project/compbio-lab/mfa76/t412/data
WORK=/project/compbio-lab/mfa76/t412/v6_work/C13r
mkdir -p $WORK
export PYTHONPATH=$CODE/src:$CODE/tools T412_GIT_SHA=$(cat $CODE/VERSION)
cd $CODE
echo "diag job ${SLURM_JOB_ID} $(hostname) $(date)"
/project/compbio-lab/mfa76/envs/t412/bin/python cruxvault/results/t412_qc2_repair/diag_corr.py \
  --real $D/tables/eic_v1_3_2_c3 --features $D/aux/t412_covstudy_features_xpe.h5 \
  --exclude tools/t412/pefold_exclude.txt --out $WORK/diag_cv.json --workers ${SLURM_CPUS_PER_TASK:-8}
echo "done $(date)"
