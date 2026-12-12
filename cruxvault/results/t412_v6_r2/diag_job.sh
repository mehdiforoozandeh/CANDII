#!/bin/bash
#SBATCH --job-name=t412-C24r2-diag
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C24r2/%x-%j.out
# Repair-B diagnosis (C24r2): per-track count-model curves of the real reference tracks and of
# one synthetic set, by run type (diag_countmodel.py).
#   cd /project/compbio-lab/mfa76/t412/code_v6_C24r2
#   export SETNAME=v6_r1_avg; sbatch cruxvault/results/t412_v6_r2/diag_job.sh
set -euo pipefail
T=/project/compbio-lab/mfa76/t412
CODE=$T/code_v6_C24r2
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
SETNAME=${SETNAME:?}
OUT=$T/v6_work/C24r2/diag; mkdir -p "$OUT"
export PYTHONPATH=$CODE/src:$CODE/tools
cd "$CODE"
[ -s "$OUT/diag_$SETNAME.tsv" ] || $PY cruxvault/results/t412_v6_r2/diag_countmodel.py \
  --data $T/data --exclude tools/t412/pefold_exclude.txt \
  --reference tools/t412/fits/countmodel_ref.json --synthetic $T/synth/$SETNAME/tables/synth \
  --set "$SETNAME" --out "$OUT/diag_$SETNAME.tsv" --workers "${SLURM_CPUS_PER_TASK:-16}"
echo "C24R2_DIAG_DONE $SETNAME $(date -Is)"
