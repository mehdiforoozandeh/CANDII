#!/bin/bash
# t409 late-fusion sweep, one setting per call: blend the control's fair prediction with one
# regression output at one weight, rescaled to 50 M reads, and score the blend on chr1, chr8, chr21.
#   sbatch sweep_score_job.sh <name> <regression pred dir> <weight of the control> [control dir]
# The control dir defaults to the seed-0 control; its cov.tsv scores the blend.
# Writes $R/sweep/pred/<name>/ and $R/sweep/scores/<name>.tsv.
set -euo pipefail
set +eu; source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; set -eu
export PYTHONUNBUFFERED=1 EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv
source $SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
NAME=$1; B=$2; W=$3; CTRL=${4:-$R/pred/control/sparse}
P=$R/sweep/pred/$NAME
cd $KIT
python -m tools.t409.late blend --a $CTRL --b $B --out $P --weight-a $W \
  --rescale-b 5e7 --index $KIT/cruxvault/results/t406/tracks.tsv
mkdir -p $R/sweep/scores
python -m tools.t409.score3 score-fair --pred $P --cov $CTRL/cov.tsv \
  --cache /scratch/mforooz/t406/entry/val_t401_seed0_sparse/score_cache/validation \
  --tracks $(ls $P/counts | sed 's/[.]h5$//') --out $R/sweep/scores/$NAME.tsv
