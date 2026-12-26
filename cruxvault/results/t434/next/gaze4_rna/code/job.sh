#!/bin/bash
# gaze4: one CPU stage on Solar.   sbatch -J g4_<stage> -c <cpus> --mem=<G> --time=<h> job.sh <script.py> [args]
#SBATCH -A compbio-lab
#SBATCH -o /project/compbio-lab/mfa76/gaze4_rna/logs/%x-%j.log
set -uo pipefail
G=/project/compbio-lab/mfa76/gaze4_rna
export OMP_NUM_THREADS="${THR:-1}" OPENBLAS_NUM_THREADS="${THR:-1}" MKL_NUM_THREADS="${THR:-1}" PYTHONUNBUFFERED=1 PYTHONNOUSERSITE=1
cd $G/code
echo "=== gaze4 $* job $SLURM_JOB_ID host=$(hostname) $(date -u)"
/project/compbio-lab/mfa76/envs/t412/bin/python "$@"
rc=$?
echo "[gaze4] exit=$rc $(date -u)"
exit $rc
