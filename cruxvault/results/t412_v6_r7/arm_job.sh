#!/bin/bash
#SBATCH --job-name=t412-C24r7-arm
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C24r7/%x-%j.out
# One set of generator round 7 (t412 plan v6, chunk C24r7): generate a chr21 version-6 set from
# $PRIORS (default tools/t412/priors_v6_r7.json: round 6 without the DNase-seq library field,
# plus the round-7 covariate-effect keys of make_priors.py), then QC v2 on it with the committed
# checks (count model, v1 covariate effects, set-level check, gate). Same cells, views,
# allocation and arms as round 6; 3 seeds. Gate: D40 (<= 2 of 8 high-weight assays fail,
# alpha 0.10, floor q 0.00 from cruxvault/results/t412_qc2_floor2/qc2_calibration.json).
#   cd /project/compbio-lab/mfa76/t412/code_v6_C24r7
#   export SETNAME=v6_r7 LIBVAR=fitted SEED=1; sbatch cruxvault/results/t412_v6_r7/arm_job.sh
#   export SETNAME=v6_r7_s6 LIBVAR=fitted SEED=6; sbatch cruxvault/results/t412_v6_r7/arm_job.sh
#   export SETNAME=v6_r7_s11 LIBVAR=fitted SEED=11; sbatch cruxvault/results/t412_v6_r7/arm_job.sh
# Each step skips when its output exists.
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C24r7
DATA=$T/data
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
SETNAME=${SETNAME:?}; LIBVAR=${LIBVAR:?}; SEED=${SEED:-0}
PRIORS=${PRIORS:-$T/code_v6_C24r7/tools/t412/priors_v6_r7.json}
N_CELLS=${N_CELLS:-18}; N_EXTRA=${N_EXTRA:-3}
SYN=$T/synth/$SETNAME; OUT=$T/v6_work/C24r7/$SETNAME
FITS=$CODE/tools/t412/fits; X=$CODE/tools/t412/pefold_exclude.txt
FEAT=$DATA/aux/t412_covstudy_features_xpe.h5
W=${SLURM_CPUS_PER_TASK:-16}; J=${SLURM_JOB_ID:-0}
export PYTHONPATH=$CODE/src:$CODE/tools
export T412_GIT_SHA=$(cat "$CODE/VERSION")
mkdir -p "$OUT"; cd "$CODE"
echo "C24r7 set $SETNAME priors $PRIORS libvar $LIBVAR seed $SEED job $J host $(hostname) $(date -Is)"
if [ ! -s "$SYN/TABLES_SHA256" ]; then
  REPO=$CODE SET=v6 PRIORS=$PRIORS OUT=$SYN CHROMS=chr21 \
    N_CELLS=$N_CELLS N_EXTRA=$N_EXTRA VIEWS=2 ARMS=depth0.50,depth0.25,depth0.125,mapq0,nodedup,crop36,crop50 \
    ALLOCATION=$FITS/allocation.json LIBVAR=$LIBVAR SEED=$SEED \
    bash $CODE/tools/t412/synthgen_job.sh
fi
echo "generated $(date -Is)"
[ -s "$OUT/countmodel.json" ] || $PY tools/t412/noisefit.py check --data "$DATA" \
  --synthetic "$SYN/tables/synth" --reference "$FITS/countmodel_ref.json" \
  --out "$OUT/countmodel.json" --workers "$W" --git-sha "$T412_GIT_SHA" --job-ids "$J"
echo "count model $(date -Is)"
[ -s "$OUT/effects/effects.json" ] || $PY tools/t412/qc2_effects.py score \
  --reference "$FITS/effects_ref.json" --synthetic "$SYN/tables/synth" --features "$FEAT" \
  --exclude "$X" --out "$OUT/effects" --chroms chr21 --workers "$W"
echo "effects $(date -Is)"
[ -s "$OUT/qc2/qc2.json" ] || $PY tools/t412/realism2.py run --real "$DATA/tables/eic_v1_3_2_c3" \
  --synthetic "$SYN/tables/synth" --features "$FEAT" --exclude "$X" \
  --calibration "$FITS/qc2_calibration.json" --out "$OUT/qc2" \
  --average "$DATA/aux/eic_v1_3_1_c3_xpe_average.h5" --allocation "$FITS/allocation.json" \
  --count-model "$OUT/countmodel.json" --effects "$OUT/effects/effects.json" \
  --chroms chr21 --seed 0 --workers "$W"
$PY tools/t412/realism2.py gate --qc2 "$OUT/qc2/qc2.json" --count-model "$OUT/countmodel.json" \
  --effects "$OUT/effects/effects.json" \
  --floor "$CODE/cruxvault/results/t412_qc2_floor2/qc2_calibration.json" || true
echo "C24R7_ARM_DONE $SETNAME $(date -Is)"
