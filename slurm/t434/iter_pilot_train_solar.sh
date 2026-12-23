#!/bin/bash
# t434 iter: a pilot training on Solar, then its proxy eval on chr21. Exploration only.
#   sbatch -J t434_i_pB_<arm>_s<k> ... iter_pilot_train_solar.sh <config name> <seed> <tag> <windows> "<eval specs>"
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=10
#SBATCH --mem=60G
#SBATCH --time=0-08:00
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
ROOTN=${ROOTN:-root_tr}; PT=${PT:-pt_tr}; CHROM=${CHROM:-chr1}   # smoke: ROOTN=root PT=pt CHROM=chr21
R=$D/$ROOTN/scratch/mforooz
CFG=${1:?config}; SEED=${2:?seed}; TAG=${3:?tag}; WIN=${4:-48000}; SPECS=${5:-k=1}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
# CHROM=all: the whole genome (no `chroms` key). DROP= (empty): keep every config key (a full-scale run).
# Complete dataset copy: ROOTN=root_full PT=pt_full (links into /project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34).
CHROMSET="\"chroms\": [\"$CHROM\"], "; [ "$CHROM" != all ] || CHROMSET=""
RUN=$D/runs/$TAG/seed$SEED
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local} $CFG seed $SEED -> $RUN"; nvidia-smi -L || true
cd $D/code
export PYTHONPATH=$D/code/src:$D/code/tools:$D/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2
$PY -m tools.t434.iter_pilot_train --config $D/code/tools/minicandi/configs/t434/$CFG --tables $D/$PT/tables/eic \
  --seed $SEED --out $RUN --remap /scratch/mforooz=$R --drop "${DROP-train_halves,heldout_loss}" \
  --set "{${CHROMSET}\"windows_seen\": $WIN${PBUD:+, \"param_budget\": $PBUD}}" --device cuda --workers 9 --holdout-from ${HOLD:-0}
echo "=== trained $(date)"
export OMP_NUM_THREADS=8
$PY -m tools.t434.iter_pilot --runs $RUN --tables $D/$PT/tables/eic --evalset $D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json \
  --out $D/out/pB_${TAG}_s$SEED.json --specs "$SPECS" --windows ${EVALWIN:-96} --chroms ${EVALCHROM:-chr21} --from-frac ${HOLD:-0}
echo "=== done $(date)"
