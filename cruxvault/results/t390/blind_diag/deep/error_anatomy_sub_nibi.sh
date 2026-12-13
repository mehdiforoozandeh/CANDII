#!/bin/bash
# submit error_anatomy jobs on Nibi (blind, score_raw + score_frag20m)
O=/scratch/mforooz/eicx_blind/diag2/error_anatomy
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py'
CMD="python $O/error_anatomy.py --code /scratch/mforooz/eicx_blind/entry/code --truth-cache /scratch/mforooz/eicx_blind/score_raw/score_cache/moesm2 --pred raw=/scratch/mforooz/eicx_blind/score_raw --pred frag20m=/scratch/mforooz/eicx_blind/score_frag20m --out $O/out"
for g in "C05M17 C05M29 C38M22" "C05M18 C05M20 C06M16" "C38M02 C38M17 C19M22" "C19M29 C28M17 C39M17"; do
  sbatch --parsable --account=def-maxwl --gres=none --cpus-per-task=2 --mem=48G --time=1:00:00 --job-name=ea_blind --output=$O/logs/%x_%j.out --wrap="$ENV; set -euo pipefail; $CMD $g"
done
