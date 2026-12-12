#!/bin/bash
#SBATCH --job-name=t412-c21-qc2abl
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --output=/project/compbio-lab/mfa76/slurm-logs/%x-%j.out
# CPU job (Solar), builder C21: QC v2 (set-level rule) of the five v5 ablation sets, v4_small
# and v5_small, each at check seeds 0 and 1 (seed 1 = the check's own noise floor: thinning and
# permutation draws). Count model: noisefit.py check against the C14_r3 reference.
# Effects are not run (the sets have no arm views), so every gate reads "incomplete".
#   cd /project/compbio-lab/mfa76/t412/code_v6_C21 && sbatch <this file>
# Each output skips when it exists.
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C21
DATA=$T/data
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
WORK=$T/v6_work/C21
CAL=$T/v6_work/C13s/calibration/qc2_calibration.json
REF=$T/v6_work/C14_r3/countmodel_ref.json
NW=${SLURM_CPUS_PER_TASK:-8}
export PYTHONPATH=$CODE/src:$CODE/tools
export T412_GIT_SHA=$(cat "$CODE/VERSION")
J=${SLURM_JOB_ID:-0}
cd "$CODE"
mkdir -p "$WORK"
echo "c21 job $J on $(hostname) code $T412_GIT_SHA $(date)"
for s in v5_no_dedup v5_no_depth v5_no_enrich v5_no_mapq v5_no_readlen v4_small v5_small; do
  case $s in v5_no_*) SYN=$T/covfx_work/ablation/$s/tables/synth ;; *) SYN=$T/synth/$s/tables/synth ;; esac
  CM=$WORK/countmodel_$s.json
  [ -s "$CM" ] || $PY tools/t412/noisefit.py check --data "$DATA" --synthetic "$SYN" \
    --reference "$REF" --out "$CM" --workers "$NW" --git-sha "$T412_GIT_SHA" --job-ids "$J"
  for seed in 0 1; do
    OUT=$WORK/seed$seed/$s
    mkdir -p "$OUT"
    [ -s "$OUT/qc2.json" ] || $PY tools/t412/realism2.py run --real "$DATA/tables/eic_v1_3_2_c3" \
      --synthetic "$SYN" --features "$DATA/aux/t412_covstudy_features_xpe.h5" \
      --exclude tools/t412/pefold_exclude.txt --calibration "$CAL" --out "$OUT" \
      --average "$DATA/aux/eic_v1_3_1_c3_xpe_average.h5" --allocation tools/t412/fits/allocation.json \
      --count-model "$CM" --chroms chr21 --seed "$seed" --workers "$NW"
    echo "  $s seed $seed: $(tail -1 "$OUT/QC2.md") $(date +%T)"
  done
done
echo "done $(date)"
