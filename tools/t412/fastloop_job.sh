#!/bin/bash
# t412 fast loop on Solar: one tables dir -> trained miniCANDI (chr1, chr8, chr21) -> scores.
#
#   sbatch tools/t412/fastloop_job.sh <tables dir> <arm name> <seed> [extra run.py args]
#   e.g. sbatch /project/compbio-lab/mfa76/t412/code/tools/t412/fastloop_job.sh \
#            /project/compbio-lab/mfa76/t412/data/tables/eic_v1_3_2_c3 original_aug 0
#
# One RTX 2080 Ti, 10 CPUs (data workers), 48 GB; 4 jobs fill cs-venus-03. Results:
# /project/compbio-lab/mfa76/t412/fastloop/runs/<arm>/seed<k>/ and one row in .../fastloop/runs.tsv.
# Per-arm mean and seed range: python tools/t412/fastloop/run.py table
#SBATCH -A compbio-lab
#SBATCH -w cs-venus-03
#SBATCH --gres=gpu:2080_ti:1
#SBATCH -c 10
#SBATCH --mem=48G
#SBATCH -t 04:00:00
#SBATCH -J t412fl
#SBATCH -o /project/compbio-lab/mfa76/slurm-logs/t412fl-%j.out
set -euo pipefail
TABLES=$1; NAME=$2; SEED=$3; shift 3
CODE=${CODE:-${T412_CODE:-/project/compbio-lab/mfa76/t412/code}}  # CODE (or T412_CODE): code dir
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
export PYTHONPATH=$CODE/src:$CODE/tools
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
STAGE=/localscratch/mfa76/t412fl_${SLURM_JOB_ID:-$$}
mkdir -p "$STAGE"
trap 'rm -rf "$STAGE"' EXIT
echo "host $(hostname) gpu ${CUDA_VISIBLE_DEVICES:-none} code $CODE start $(date -Is)"
# one-time eval prep (prep.py eval); the first job does it, the others wait on the lock
R=/project/compbio-lab/mfa76/t412/data
EVAL=$R/eval/fastloop
mkdir -p "$R/eval"
(
  flock 9
  if [ ! -f "$EVAL/evalset_c3.json" ] || [ ! -f "$EVAL/baselines/oracle_floor/seed0/oracle_floor.json" ]; then
    # PI paired-end hold-out fold (2026-12-08): fold rows are in_eic = val in eic_v1_3_2_c3,
    # and the fold experiments are the holdout every arm loses
    "$PY" "$CODE/tools/t412/fastloop/prep.py" eval --tables "$R/tables/eic_v1_3_2_c3" \
        --evalset "$R/eval/eic_v1_3_1_c3/evalset_sparse.json" --out "$EVAL" \
        --holdout-file "$CODE/tools/t412/pefold_holdout.txt"
  fi
) 9>"$R/eval/.fastloop_prep.lock"
"$PY" "$CODE/tools/t412/fastloop/run.py" --tables "$TABLES" --name "$NAME" --seed "$SEED" \
    --device cuda --workers 9 --stage-dir "$STAGE" "$@"
echo "end $(date -Is)"
