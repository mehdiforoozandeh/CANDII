#!/bin/bash
# submit error_anatomy jobs on Fir (validation, raw board + 20 M depth cap board)
O=/scratch/mforooz/eicx_blind/diag2/error_anatomy
V=/scratch/mforooz/eicx/val
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 EIC_CLUSTER=fir; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py'
CMD="python $O/error_anatomy.py --code /scratch/mforooz/eicx/entry/code --truth-cache $V/score_cache --pred valraw=$V/rcp_combo_w2x_unet_s0_raw --pred valcap=$V/rcp_s0_depthcap --out $O/out"
for g in "C02M22 C04M16 C10M17" "C17M29 C36M18 C03M02"; do
  sbatch --parsable --account=def-maxwl --gres=none --cpus-per-task=6 --mem=24G --time=1:00:00 --job-name=ea_val --output=$O/logs/%x_%j.out --wrap="$ENV; set -euo pipefail; $CMD $g"
done
