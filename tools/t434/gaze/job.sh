#!/bin/bash
# One stage of the t434 data study. sbatch sets cpus, mem, time and the job name.
#   sbatch ... job.sh <stage module> [threads per process]
#SBATCH --account=def-maxwl
#SBATCH --gres=none
exec 2>&1
set -uo pipefail
G=/scratch/mforooz/t434/gaze
module load python/3.11 scipy-stack 2>/dev/null
export OMP_NUM_THREADS="${2:-1}" OPENBLAS_NUM_THREADS="${2:-1}" MKL_NUM_THREADS="${2:-1}"
export MPLBACKEND=Agg PYTHONUNBUFFERED=1 PYTHONNOUSERSITE=1
cd "$G/code"
echo "=== gaze $1 job $SLURM_JOB_ID host=$(hostname) $(date -u)"
/scratch/mforooz/enctest_env/bin/python -m tools.t434.gaze."$1"
rc=$?
echo "[gaze] exit=$rc $(date -u)"
exit $rc
