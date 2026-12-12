#!/bin/bash
#SBATCH --job-name=t412-nuisance
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/project/compbio-lab/mfa76/slurm-logs/%x-%j.out
# t412 chunk C17 on Solar (CPU): per-track nuisance statistics of the fold-free uniform-layer
# training pooled base rows, then the mixed-model fit -> nuisance_bounds.json and NUISANCE.md
# (tools/t412/nuisance.py). Run from the chunk's own code directory:
#   cd /project/compbio-lab/mfa76/t412/code_v6_C17 && sbatch tools/t412/nuisance_job.sh
# Env (optional): CODE (default: the submit directory), WORK (output dir), CHROMS, MEASURE_JOB
# (the job id that wrote an existing $WORK/tracks.tsv; recorded in slurm_job_ids).
set -euo pipefail
CODE=${CODE:-$SLURM_SUBMIT_DIR}
WORK=${WORK:-/project/compbio-lab/mfa76/t412/v6_work/C17}
CHROMS=${CHROMS:-chr1,chr8,chr21}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
D=/project/compbio-lab/mfa76/t412/data
export PYTHONPATH=$CODE/src:$CODE/tools T412_DATA=$D
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$WORK"
if [ ! -s "$WORK/tracks.tsv" ]; then
  $PY "$CODE/tools/t412/nuisance.py" measure --table "$D/tables/eic_v1_3_2_c3/measurements.tsv" \
      --features "$D/aux/t412_covstudy_features_xpe.h5" --exclude "$CODE/tools/t412/pefold_exclude.txt" \
      --out "$WORK" --chroms "$CHROMS" --workers "${SLURM_CPUS_PER_TASK:-8}"
fi
$PY "$CODE/tools/t412/nuisance.py" fit --tracks "$WORK/tracks.tsv" --out "$WORK/nuisance_bounds.json" \
    --report "$WORK/NUISANCE.md" --job-ids "${MEASURE_JOB:+$MEASURE_JOB,}$SLURM_JOB_ID" --git-sha "$(cat "$CODE/VERSION")" \
    --chroms "$CHROMS"
echo "DONE $(date)"
