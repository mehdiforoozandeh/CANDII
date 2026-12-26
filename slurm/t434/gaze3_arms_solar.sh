#!/bin/bash
# t434 gaze3 arms: one chr1 pilot training of one arm, then its three-condition proxy score. Exploration only.
#   sbatch -J g3a_<arm>_s<k> -o $A/logs/%x-%j.out gaze3_arms_solar.sh <arm> <seed>
# arms: plain | nodna | seqtracks | droplab | droplabgroup | gcscalar. SCOREONLY=<run dir> scores an existing run.
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-01:30
set -euo pipefail
A=/project/compbio-lab/mfa76/gaze3/arms; D=/project/compbio-lab/mfa76/t434_iter
ARM=${1:?arm}; SEED=${2:?seed}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
BASE=$D/runs/c1_base/seed0/pilot_config.json      # the plain chr1 pilot: 64,000 windows of chr1
TABLES=$D/pt_tr/tables/eic; W=25                  # W: the width of the plain model (gaze3_arms_prep.py)
case $ARM in
  plain)        SET='{}' ;;
  nodna)        SET="{\"dna\": \"off\", \"width\": $W}" ;;
  seqtracks)    SET="{\"dna\": \"precomputed\", \"dna_embedding_h5\": \"$A/seqemb\", \"dna_embedding_dim\": 4, \"dna_embedding_norm\": false, \"width\": $W}" ;;
  droplab)      SET='{"covariate_drop_fields": ["lab_id"]}' ;;
  droplabgroup) SET='{"covariate_drop_fields": ["lab_id", "platform_id", "donor_id"]}' ;;
  gcscalar)     SET='{}'; TABLES=$A/pt_gc/tables/eic ;;
  *) echo "unknown arm $ARM"; exit 2 ;;
esac
RUN=${SCOREONLY:-$A/runs/$ARM/seed$SEED}
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local} $ARM seed $SEED -> $RUN"
cd $A/code
export PYTHONPATH=$A/code/src:$A/code/tools:$A/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
T0=$(date +%s)
if [ -z "${SCOREONLY:-}" ] && [ ! -f $RUN/DONE ]; then
  $PY -m tools.t434.iter_pilot_train --config $BASE --tables $TABLES --seed $SEED --out $RUN \
    --set "$SET" --device cuda --workers 9
fi
T1=$(date +%s); echo "=== trained $(date) train_seconds $((T1 - T0))"
export OMP_NUM_THREADS=6
$PY -m tools.t434.gaze3_arms_score --run $RUN --tables $TABLES \
  --evalset $D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json \
  --out $A/out/${ARM}_s$SEED.json --gcclass $A/score/chr21_gcclass.npy
echo "=== done $(date) eval_seconds $(($(date +%s) - T1))"
