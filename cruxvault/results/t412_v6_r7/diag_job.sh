#!/bin/bash
#SBATCH --job-name=t412-C24r7-diag
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C24r7/%x-%j.out
# Round 7 diagnosis (t412 plan v6, chunk C24r7): diag.py on the real tables and the three
# round-6 sets, with the v1 effects reference. Writes $OUT/diag.json.
#   cd /project/compbio-lab/mfa76/t412/code_v6_C24r7; sbatch cruxvault/results/t412_v6_r7/diag_job.sh
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C24r7
DATA=$T/data
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
OUT=$T/v6_work/C24r7/diag
W=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$OUT"; cd "$CODE"
export PYTHONPATH=$CODE/src:$CODE/tools
echo "C24r7 diag job ${SLURM_JOB_ID:-0} host $(hostname) $(date -Is)"
[ -s "$OUT/diag.json" ] || $PY cruxvault/results/t412_v6_r7/diag.py \
  --real "$DATA/tables/eic_v1_3_2_c3" --features "$DATA/aux/t412_covstudy_features_xpe.h5" \
  --exclude tools/t412/pefold_exclude.txt --reference tools/t412/fits/effects_ref.json \
  --synthetic $T/synth/v6_r6/tables/synth $T/synth/v6_r6_s6/tables/synth $T/synth/v6_r6_s11/tables/synth \
  --out "$OUT/diag.json" --workers "$W"
echo "C24R7_DIAG_DONE $(date -Is)"
