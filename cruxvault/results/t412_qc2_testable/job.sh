#!/bin/bash
#SBATCH --job-name=t412-C13t-effects
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C13t/%x-%j.out
# CPU job (t412 plan v6, chunk C13t, D35): the covariate-effect reference with run-type strata
# (tools/t412/qc2_effects.py reference, chr21) and its held-out calibration, then the round-4
# sets rescored against it. Submit from the chunk's own code dir:
#   cd /project/compbio-lab/mfa76/t412/code_v6_C13t && sbatch cruxvault/results/t412_qc2_testable/job.sh
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C13t; D=$T/data; OUT=$T/v6_work/C13t
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
FEAT=$D/aux/t412_covstudy_features_xpe.h5; X=$CODE/tools/t412/pefold_exclude.txt
W=${SLURM_CPUS_PER_TASK:-1}
export PYTHONPATH=$CODE/src:$CODE/tools
export T412_GIT_SHA=$(cat "$CODE/VERSION")
echo "job $SLURM_JOB_ID sha $T412_GIT_SHA $(date -Is)"
[ -s "$OUT/ref/effects_ref.json" ] || $PY "$CODE/tools/t412/qc2_effects.py" reference \
  --real "$D/tables/eic_v1_3_2_c3" --features "$FEAT" --exclude "$X" --out "$OUT/ref" \
  --chroms chr21 --workers "$W"
echo "reference $(date -Is)"
for s in v6_r4 v6_r4_s6 v6_r4_ctrllv; do
  [ -s "$OUT/$s/effects.json" ] || $PY "$CODE/tools/t412/qc2_effects.py" score \
    --reference "$OUT/ref/effects_ref.json" --synthetic "$T/synth/$s/tables/synth" \
    --features "$FEAT" --exclude "$X" --out "$OUT/$s" --chroms chr21 --workers "$W"
  echo "score $s $(date -Is)"
done
echo "done $(date -Is)"
