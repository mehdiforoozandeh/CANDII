#!/bin/bash
#SBATCH --job-name=t412-C24r5-arm
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C24r5/%x-%j.out
# One set of generator round 5 (t412 plan v6, chunk C24r5): generate a chr21 version-6 set from
# tools/t412/priors_v6_r5.json (round 4 plus the ATAC fragment pairs access.pair.accessibility_atac.*
# and view.snr_sd = 0.213), then QC v2 on it (count model, covariate effects, set-level check,
# gate). Same cells, views, allocation and arms as round 4. Default (D34): library variation on
# chipseq-control only (LIBVAR=fitted with library.var_only.chipseq-control = 1); 3 seeds.
#   cd /project/compbio-lab/mfa76/t412/code_v6_C24r5
#   export SETNAME=v6_r5 LIBVAR=fitted SEED=1; sbatch cruxvault/results/t412_v6_r5/arm_job.sh
#   export SETNAME=v6_r5_s6 LIBVAR=fitted SEED=6; sbatch cruxvault/results/t412_v6_r5/arm_job.sh
#   export SETNAME=v6_r5_s11 LIBVAR=fitted SEED=11; sbatch cruxvault/results/t412_v6_r5/arm_job.sh
# Each step skips when its output exists.
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C24r5
DATA=$T/data
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
SETNAME=${SETNAME:?}; LIBVAR=${LIBVAR:?}; SEED=${SEED:-0}
N_CELLS=${N_CELLS:-18}; N_EXTRA=${N_EXTRA:-3}
SYN=$T/synth/$SETNAME; OUT=$T/v6_work/C24r5/$SETNAME
FITS=$CODE/tools/t412/fits; X=$CODE/tools/t412/pefold_exclude.txt
FEAT=$DATA/aux/t412_covstudy_features_xpe.h5
W=${SLURM_CPUS_PER_TASK:-16}; J=${SLURM_JOB_ID:-0}
export PYTHONPATH=$CODE/src:$CODE/tools
export T412_GIT_SHA=$(cat "$CODE/VERSION")
mkdir -p "$OUT"; cd "$CODE"
echo "C24r5 set $SETNAME libvar $LIBVAR seed $SEED job $J host $(hostname) $(date -Is)"
if [ ! -s "$SYN/TABLES_SHA256" ]; then
  REPO=$CODE SET=v6 PRIORS=$CODE/tools/t412/priors_v6_r5.json OUT=$SYN CHROMS=chr21 \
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
  --effects "$OUT/effects/effects.json" || true
echo "C24R5_ARM_DONE $SETNAME $(date -Is)"
