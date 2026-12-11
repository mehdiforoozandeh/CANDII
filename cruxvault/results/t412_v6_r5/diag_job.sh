#!/bin/bash
#SBATCH --job-name=t412-C24r5-diag
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C24r5/%x-%j.out
# Round-4 diagnosis (t412 plan v6, chunk C24r5): per-pair covariate-effect values of the round-3
# set (seed 1) with the setup of each pair, and the setup of every real reference pair, chr21.
#   cd /project/compbio-lab/mfa76/t412/code_v6_C24r5; export SETNAME=v6_r3; sbatch cruxvault/results/t412_v6_r5/diag_job.sh
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C24r5
DATA=$T/data
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
SETNAME=${SETNAME:?}
OUT=$T/v6_work/C24r5/diag_$SETNAME
mkdir -p "$OUT"; cd "$CODE"
export PYTHONPATH=$CODE/src:$CODE/tools
[ -s "$OUT/syn_pair_values.tsv" ] || $PY cruxvault/results/t412_v6_r5/effects_diag.py \
  --synthetic "$T/synth/$SETNAME/tables/synth" --real "$DATA/tables/eic_v1_3_2_c3" \
  --features "$DATA/aux/t412_covstudy_features_xpe.h5" --exclude tools/t412/pefold_exclude.txt \
  --out "$OUT" --chroms chr21 --workers "${SLURM_CPUS_PER_TASK:-16}"
echo "C24R5_DIAG_DONE $SETNAME $(date -Is)"
