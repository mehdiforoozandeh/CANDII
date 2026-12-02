#!/bin/bash
# sbatch sub.sh probe   -> GPU MIG slice, chr21, 5 validation targets x 10 input arms (probe.py)
# sbatch --gres=none --cpus-per-task=2 --mem=32000M --time=1:30:00 sub.sh blind
#                       -> CPU, existing blind predictions vs the model's Average input (blind_vs_avg.py)
# Env lines copied from ../output_covariates/sub_oc_probe.sh (works on Nibi).
#SBATCH --account=def-maxwl
#SBATCH --gres=gpu:nvidia_h100_80gb_hbm3_1g.10gb:1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24000M
#SBATCH --time=2:00:00
set -euo pipefail
WHAT=$1
O=/scratch/mforooz/eicx_blind/cause/sparse_inputs
KIT=/scratch/mforooz/eicx_blind/kit/onion_kit/RCP9
VAL_RUN=/project/def-maxwl/mforooz/ONION/runs_rcp/rcp_combo_w2x_unet/seed0
BLIND_RUN=/project/def-maxwl/mforooz/ONION/runs_rcp/rcp_combo_w2x_unet/seed0_blindavg
T=/project/def-maxwl/mforooz/ONION/tables
set +u; module load python/3.10.13; set -u
virtualenv --no-download "$SLURM_TMPDIR/venv" >/dev/null
source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q --upgrade pip
pip install --no-index -q -r "$KIT/requirements-fir.txt"
pip install --no-index -q --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
if [ "$WHAT" = probe ]; then
  python3 $O/probe.py $KIT $VAL_RUN $T/eic_v1_2 $O/val_inputs.tsv $O/probe
else
  python3 $O/blind_vs_avg.py $KIT $BLIND_RUN $T/eic_v1_2_blind \
    /scratch/mforooz/eicx_blind/entry/cov_blind.tsv $O/blind_targets.tsv \
    /scratch/mforooz/eicx_blind/tv_blindavg/counts $O/blind_vs_avg.tsv
fi
