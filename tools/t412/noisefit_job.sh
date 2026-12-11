#!/bin/bash
#SBATCH --job-name=t412-noisefit
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/project/compbio-lab/mfa76/slurm-logs/%x-%j.out
# CPU job (Solar): the per-assay NB dispersion fit, the count-model reference and the
# count-model check of v4_small and v5_small (tools/t412/noisefit.py; plan v6, chunk C14).
#   cd $CODE && sbatch tools/t412/noisefit_job.sh
# Env (defaults below): CODE (synced code dir, has VERSION), WORK (outputs), DATA, PY, STEPS
# (any of: fit reference check). Each step skips when its output exists.
set -euo pipefail
CODE=${CODE:-$SLURM_SUBMIT_DIR}
WORK=${WORK:-/project/compbio-lab/mfa76/t412/v6_work/C14}
DATA=${DATA:-/project/compbio-lab/mfa76/t412/data}
PY=${PY:-/project/compbio-lab/mfa76/envs/t412/bin/python}
SYN=${SYN:-/project/compbio-lab/mfa76/t412/synth}
STEPS=${STEPS:-fit reference check}
export PYTHONPATH=$CODE/src:$CODE/tools
SHA=$(cat "$CODE/VERSION")
J=${SLURM_JOB_ID:-0}
W=${SLURM_CPUS_PER_TASK:-8}
mkdir -p "$WORK"
cd "$CODE"
echo "noisefit job $J on $(hostname) code $SHA $(date)"
for step in $STEPS; do
  case $step in
    fit)
      [ -s "$WORK/noise_params.json" ] || $PY tools/t412/noisefit.py fit --data "$DATA" \
        --exclude tools/t412/pefold_exclude.txt --out "$WORK/noise_params.json" \
        --workers "$W" --git-sha "$SHA" --job-ids "$J" ;;
    reference)
      [ -s "$WORK/countmodel_ref.json" ] || $PY tools/t412/noisefit.py reference --data "$DATA" \
        --exclude tools/t412/pefold_exclude.txt --out "$WORK/countmodel_ref.json" \
        --workers "$W" --git-sha "$SHA" --job-ids "$J" ;;
    check)
      for s in v4_small v5_small; do
        [ -s "$WORK/countmodel_$s.json" ] || $PY tools/t412/noisefit.py check --data "$DATA" \
          --synthetic "$SYN/$s/tables/synth" --reference "$WORK/countmodel_ref.json" \
          --out "$WORK/countmodel_$s.json" --workers "$W" --git-sha "$SHA" --job-ids "$J"
      done ;;
  esac
done
echo "done $(date)"
