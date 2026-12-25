#!/bin/bash
# gaze3: one CPU stage on Solar.   sbatch -J gaze3_<stage> -c <cpus> --mem=<G> --time=<h> job.sh <script.py> [args]
#SBATCH -A compbio-lab
#SBATCH -o /project/compbio-lab/mfa76/gaze3/logs/%x-%j.log
set -uo pipefail
G=/project/compbio-lab/mfa76/gaze3
export OMP_NUM_THREADS="${THR:-1}" OPENBLAS_NUM_THREADS="${THR:-1}" MKL_NUM_THREADS="${THR:-1}" PYTHONUNBUFFERED=1 PYTHONNOUSERSITE=1
cd $G/code
echo "=== gaze3 $* job $SLURM_JOB_ID host=$(hostname) $(date -u)"
/project/compbio-lab/mfa76/envs/t412/bin/python "$@"
rc=$?
echo "[gaze3] exit=$rc $(date -u)"
exit $rc
