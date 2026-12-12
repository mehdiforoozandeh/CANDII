#!/bin/bash
# sub_floor.sh <track ...> : one blind_floor job per track on Nibi
D=/scratch/mforooz/eicx_blind/diag; C=$D/code
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py pyBigWig'
TR=orig=/scratch/maxwl/epi_imputation/data/synapse/blind_truth,se=/scratch/mforooz/onion/eic/truth/se_unnormalized
mkdir -p $D/logs $D/floor
for T in "$@"; do
  J=$(sbatch --parsable --account=def-maxwl --gres=none --job-name=eicx_diag_floor_$T --cpus-per-task=2 --mem=16G --time=1:00:00 \
    --output=$D/logs/%x_%j.out --wrap="$ENV; set -euo pipefail; cd $C; python $C/blind_floor.py --code $C --cov /scratch/mforooz/eicx_blind/entry/cov_blind.tsv --pred /scratch/mforooz/eicx_blind/tv_blindavg --track $T --out $D/floor --truths $TR")
  echo "$T $J" | tee -a $D/JOBS.txt
done
