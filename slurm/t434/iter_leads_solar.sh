#!/bin/bash
# t434 iter-leads: a pilot training on Solar from code_leads/, then its proxy eval. Exploration only.
#   sbatch -J t434_i_L_<arm>_s<k> -o $D/logs/%x-%j.out iter_leads_solar.sh <config name> <seed> <tag> <windows> "<eval specs>"
# env: ROOTN PT CHROM HOLD EVALWIN EVALCHROM as iter_pilot_train_solar.sh; EXTRA = more --set JSON
# members (e.g. '"sc_code": 8'); WIDE=1 sets sc_wide_tables to the tables of this run; DROP = config
# keys to drop (default train_halves,heldout_loss); REGION = --region-bins; DENOISE=1 also scores denoising.
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-03:00
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
ROOTN=${ROOTN:-root_tr}; PT=${PT:-pt_tr}; CHROM=${CHROM:-chr1}
R=$D/$ROOTN/scratch/mforooz
CFG=${1:?config}; SEED=${2:?seed}; TAG=${3:?tag}; WIN=${4:-48000}; SPECS=${5:-k=1}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
RUN=$D/runs/$TAG/seed$SEED
SET="\"chroms\": [\"$CHROM\"], \"windows_seen\": $WIN"
[ -z "${WIDE:-}" ] || SET="$SET, \"sc_wide_tables\": \"$D/$PT/tables/eic\""
[ -z "${EXTRA:-}" ] || SET="$SET, $EXTRA"
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local} $CFG seed $SEED -> $RUN"; nvidia-smi -L || true
cd $D/code_leads
export PYTHONPATH=$D/code_leads/src:$D/code_leads/tools:$D/code_leads PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
T0=$(date +%s)
$PY -m tools.t434.iter_pilot_train --config $D/code_leads/tools/minicandi/configs/t434/$CFG --tables $D/$PT/tables/eic \
  --seed $SEED --out $RUN --remap /scratch/mforooz=$R --drop "${DROP-train_halves,heldout_loss}" \
  --set "{$SET}" --device cuda --workers 9 --holdout-from ${HOLD:-0}
T1=$(date +%s); echo "=== trained $(date) train_seconds $((T1 - T0))"
export OMP_NUM_THREADS=6
$PY -m tools.t434.iter_pilot --runs $RUN --tables $D/$PT/tables/eic --evalset $D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json \
  --out $D/out/pL_${TAG}_s$SEED.json --specs "$SPECS" --windows ${EVALWIN:-96} --chroms ${EVALCHROM:-chr21} --from-frac ${HOLD:-0} --coarse 40,200 --region-bins ${REGION:-0}
[ -z "${DENOISE:-}" ] || $PY -m tools.t434.iter_pilot --runs $RUN --tables $D/$PT/tables/eic --evalset $D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json \
  --out $D/out/pL_${TAG}_s${SEED}_denoise.json --specs "$SPECS" --windows ${EVALWIN:-96} --chroms ${EVALCHROM:-chr21} --from-frac ${HOLD:-0} --coarse 40,200 --region-bins ${REGION:-0} --task denoise
echo "=== done $(date) eval_seconds $(($(date +%s) - T1))"
