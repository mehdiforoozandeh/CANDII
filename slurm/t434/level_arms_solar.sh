#!/bin/bash
# t434 level line: one chr1 pilot training of one level arm, then its three kit scores. Exploration only. Rerun-safe.
#   sbatch [-p cs-gpu-research] -J lv_<arm>_s<k> -o $L/logs/%x-%j.out level_arms_solar.sh <arm> <seed>
# arms: levelout | levelboth
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-02:30
#SBATCH --requeue
set -euo pipefail
L=/project/compbio-lab/mfa76/explore/level; D=/project/compbio-lab/mfa76/t434_iter; KIT=/project/compbio-lab/mfa76/explore/evalkit
ARM=${1:?arm}; SEED=${2:?seed}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
BASE=$D/runs/c1_base/seed0/pilot_config.json
case $ARM in
  levelout)  SET='{"level_covariate": "output", "level_dropout": 0.3}' ;;
  levelboth) SET='{"level_covariate": "both", "level_dropout": 0.3}' ;;
  *) echo "unknown arm $ARM"; exit 2 ;;
esac
RUN=$L/runs/$ARM/seed$SEED
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local} $ARM seed $SEED -> $RUN"; nvidia-smi -L || true
cd $L/code
export PYTHONPATH=$L/code/src:$L/code/tools:$L/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
T0=$(date +%s)
if [ ! -f $RUN/DONE ]; then
  $PY -m tools.t434.iter_pilot_train --config $BASE --tables $L/pt_oracle/tables/eic --seed $SEED --out $RUN \
    --set "$SET" --device cuda --workers 9
fi
echo "=== trained $(date) train_seconds $(($(date +%s) - T0))"
for KIND in fair oracle unknown; do
  OUT=$L/out/${ARM}_${KIND}_s$SEED.json
  if [ -s $OUT ] && grep -q '"complete": *true' $OUT; then echo "scored $KIND"; continue; fi
  bash $KIT/score.sh $RUN $OUT --name ${ARM}_${KIND}_s$SEED --code $L/code --tables $L/pt_$KIND/tables/eic --workers 3 --crps-workers 2
done
echo "=== done $(date)"
