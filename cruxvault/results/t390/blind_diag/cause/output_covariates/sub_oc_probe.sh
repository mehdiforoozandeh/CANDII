#!/bin/bash
# sbatch sub_oc_probe.sh <val|blind>   (Nibi, CPU, chr21 only)
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=8
#SBATCH --mem=48000M
#SBATCH --time=2:00:00
set -euo pipefail
SPLIT=$1
KIT=/scratch/mforooz/eicx_blind/kit/onion_kit/RCP9_i72
RUN=/project/def-maxwl/mforooz/ONION/runs_rcp/rcp_combo_w2x_unet/seed0_blindavg
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_2_blind
EVALSET=/project/def-maxwl/mforooz/ONION/eval/eic_v1_2_blind_tv/evalset_blind.json
D=/scratch/mforooz/eicx_blind/cause/output_covariates
set +u; module load python/3.10.13; set -u
virtualenv --no-download "$SLURM_TMPDIR/venv" >/dev/null
source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q --upgrade pip
pip install --no-index -q -r "$KIT/requirements-fir.txt"
pip install --no-index -q --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
python3 $D/oc_probe.py $KIT $RUN $TABLES $EVALSET $SPLIT $D/$SPLIT cpu $D/spec_$SPLIT.json
