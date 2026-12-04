#!/bin/bash
D=/scratch/mforooz/eicx/val/ens; C=/scratch/mforooz/eicx/entry/code; V=/scratch/mforooz/eicx/val
SYN=/project/def-maxwl/mforooz/DATA_EIC_SYNAPSE
ENV='source /etc/profile >/dev/null 2>&1; export EIC_CLUSTER=fir; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py pyBigWig'
mkdir -p $D/logs $D/stats $D/avgcache
for f in $(ls $SYN/validation_data | grep -E "M(01|02|16|17|18|20|22|29)\.bigwig$"); do
  T=${f%.bigwig}
  P=$V/rcp_s0_depthcap/raw/$T/$T.npy; [ -f $P ] || P=$V/rcp_combo_w2x_unet_s0_raw/raw/$T/$T.npy
  [ -f $P ] || { echo "no pred $T"; continue; }
  J=$(sbatch --parsable --account=def-maxwl --gres=none --job-name=eicx_ens_$T --cpus-per-task=2 --mem=16G --time=1:00:00 --output=$D/logs/%x_%j.out \
    --wrap="$ENV; set -euo pipefail; python $D/ens_fit.py stats --code $C --exp $T --pred $P --avg-dir $SYN/training_data --avg-cache $D/avgcache --truth-dir $SYN/validation_data --out $D/stats")
  echo "$T $J $P" | tee -a $D/JOBS.txt
done
