#!/bin/bash
# t409 late fusion, one sparse target per array task: the ChromImpute-like regression with the
# chosen neighbour pool (tools/t409/late.py predict -> tools/t406/xcell_regress.py).
#   sbatch --array=0-42%12 late_job.sh <pool: empirical|ontology> <out dir> [xcell_regress args...]
# The environment is t406's (StdEnv/2023, python/3.11, scipy-stack, a venv with h5py).
set -euo pipefail
set +eu   # /etc/profile and module fail under -e and -u
source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv
source $SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
POOL=$1; OUT=$2; shift 2
cd $KIT
python -m tools.t409.late predict --pool $POOL --ontology $R/neighbors/ontology.tsv \
  --task ${SLURM_ARRAY_TASK_ID:-0} --assignment $KIT/cruxvault/results/t406/sparse/assignment.tsv \
  --index $KIT/cruxvault/results/t406/tracks.tsv \
  --tables /project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2/measurements.tsv \
  --average /scratch/mforooz/onion/aux/eic_v1_3_2_average.h5 --out $OUT "$@"
