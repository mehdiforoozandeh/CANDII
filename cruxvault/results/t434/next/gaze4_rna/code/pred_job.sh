#!/bin/bash
# gaze4: pilot-model predictions on CPU.  sbatch -J g4_pred -c 4 --mem=14G --time=8:00:00 pred_job.sh <chroms> <part k/n> [extra args]
#SBATCH -A compbio-lab
#SBATCH -o /project/compbio-lab/mfa76/gaze4_rna/logs/%x-%A_%a.log
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
G=/project/compbio-lab/mfa76/gaze4_rna
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
cd $D/code
export PYTHONPATH=$G/code:$D/code/src:$D/code/tools:$D/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK CUDA_VISIBLE_DEVICES=""
echo "=== $(hostname) $(date) job $SLURM_JOB_ID $*"
CH=$1; PART=$2; shift 2
PART=${PART/ARR/${SLURM_ARRAY_TASK_ID:-0}}   # "ARR/8" in a job array -> "<task>/8"
$PY $G/code/pred4.py --run $D/runs/c1_base/seed0 --tables $D/pt_full/tables/eic --remap $D/root_tr=/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34/root \
  --evalset $D/pt_full/eval/eic/evalset.json --out ${OUTDIR:-$G/pred} --winfile ${WINFILE:-$G/cache/wins.json} --chroms $CH --part $PART "$@"
echo "=== done $(date)"
