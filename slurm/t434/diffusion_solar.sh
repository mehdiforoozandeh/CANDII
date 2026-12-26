#!/bin/bash
# t434 diffusion: a pilot training on Solar from explore/diffusion/code, then its proxy eval.
# Exploration only. Rerun-safe: train.py resumes (or skips on DONE); a finished score file is kept.
#   sbatch -J t434_df_<arm>_s<k> -o $E/logs/%x-%j.out [-p cs-gpu-research --requeue] \
#       diffusion_solar.sh <config under configs/t434> <seed> <tag> <windows> "<eval specs>"
# env: EXTRA = more --set JSON members; EVALWIN (96); DENOISE=1 also scores the denoising task with
# one plain pass; TRAINONLY=1 skips the eval.
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:2080_ti:1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-04:00
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter              # the pilot tree: data and tables, read only
E=/project/compbio-lab/mfa76/explore/diffusion
R=$D/root_tr/scratch/mforooz
CFG=${1:?config}; SEED=${2:?seed}; TAG=${3:?tag}; WIN=${4:-64000}; SPECS=${5:-k=1}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
RUN=$E/runs/$TAG/seed$SEED
SET="\"chroms\": [\"chr1\"], \"windows_seen\": $WIN"
[ -z "${EXTRA:-}" ] || SET="$SET, $EXTRA"
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local} $CFG seed $SEED -> $RUN"; nvidia-smi -L || true
cd $E/code
export PYTHONPATH=$E/code/src:$E/code/tools:$E/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
T0=$(date +%s)
$PY -m tools.t434.iter_pilot_train --config $E/code/tools/minicandi/configs/t434/$CFG --tables $D/pt_tr/tables/eic \
  --seed $SEED --out $RUN --remap /scratch/mforooz=$R --drop "train_halves,heldout_loss" \
  --set "{$SET}" --device cuda --workers 9
T1=$(date +%s); echo "=== trained $(date) train_seconds $((T1 - T0))"
[ -z "${TRAINONLY:-}" ] || exit 0
export OMP_NUM_THREADS=6
EV=$D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json
score() {   # <out json> <specs> [more args]
  local out=$1 specs=$2; shift 2
  if [ -f "$out" ] && $PY -c "import json,sys; d=json.load(open('$out')); sys.exit(0 if len({r['track'] for r in d['rows']})==45 else 1)"; then
    echo "keep $out"; return 0; fi
  $PY -m tools.t434.iter_pilot --runs $RUN --tables $D/pt_tr/tables/eic --evalset $EV --out $out \
    --specs "$specs" --windows ${EVALWIN:-96} --chroms chr21 "$@"
}
score $E/out/df_${TAG}_s$SEED.json "$SPECS"
[ -z "${DENOISE:-}" ] || score $E/out/df_${TAG}_s${SEED}_denoise.json "k=1" --task denoise
echo "=== done $(date) eval_seconds $(($(date +%s) - T1))"
