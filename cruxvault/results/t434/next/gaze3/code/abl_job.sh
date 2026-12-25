#!/bin/bash
#SBATCH -A compbio-lab
#SBATCH -o /project/compbio-lab/mfa76/gaze3/logs/%x-%j.log
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter; G=/project/compbio-lab/mfa76/gaze3
cd $D/code
export PYTHONPATH=$G/code:$D/code/src:$D/code/tools:$D/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK CUDA_VISIBLE_DEVICES=""
echo "=== $(hostname) $(date) job $SLURM_JOB_ID $*"
/project/compbio-lab/mfa76/envs/t412/bin/python $G/code/${SCRIPT:-dna_abl.py} "$@"
echo "=== done $(date)"
