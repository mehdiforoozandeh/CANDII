#!/bin/bash
#SBATCH --job-name=t412-C24r6b-qc
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C24r6b/%x-%j.out
# QC v2 only (t412 plan v6, chunk C24r6, rerun "b"): score an existing round-6 set (made by
# arm_job.sh, jobs 513526-513528) with the effects scorer reverted to v1 (exp/t412-synthetic-data
# 7bf38421; the v2 reference was "too lax" by its own band). No generation: stops if the set is
# missing. Count model, covariate effects, set-level check, gate.
#   cd /project/compbio-lab/mfa76/t412/code_v6_C24r6b
#   export SETNAME=v6_r6; sbatch cruxvault/results/t412_v6_r6/qc_job.sh   (also v6_r6_s6, v6_r6_s11)
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C24r6b
DATA=$T/data
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
SETNAME=${SETNAME:?}
N_CELLS=${N_CELLS:-18}; N_EXTRA=${N_EXTRA:-3}
SYN=$T/synth/$SETNAME; OUT=$T/v6_work/C24r6b/$SETNAME
FITS=$CODE/tools/t412/fits; X=$CODE/tools/t412/pefold_exclude.txt
FEAT=$DATA/aux/t412_covstudy_features_xpe.h5
W=${SLURM_CPUS_PER_TASK:-16}; J=${SLURM_JOB_ID:-0}
export PYTHONPATH=$CODE/src:$CODE/tools
export T412_GIT_SHA=$(cat "$CODE/VERSION")
mkdir -p "$OUT"; cd "$CODE"
echo "C24r6b QC of set $SETNAME job $J host $(hostname) $(date -Is)"
[ -s "$SYN/TABLES_SHA256" ] || { echo "set $SYN missing; QC only, no generation" >&2; exit 1; }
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
echo "C24R6B_QC_DONE $SETNAME $(date -Is)"
