#!/bin/bash
# Fir CPU job: training-fit probe on chr21, same-track other-view input arm (base and no-clip).
#SBATCH --account=def-maxwl --gres=none --cpus-per-task=8 --mem=32000M --time=2:00:00
#SBATCH --job-name=hcc_probe_sv --exclude=fc10713,fc10715,fc30557
KIT=/project/def-maxwl/mforooz/onion_kit/RCP9
O=/project/def-maxwl/mforooz/ONION
RUN=$O/runs_rcp/rcp_combo_w2x_unet/seed0
D=/scratch/mforooz/eicx_blind/cause/high_count_compression
source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.10.13
set -eo pipefail
virtualenv --no-download "$SLURM_TMPDIR/venv"; source "$SLURM_TMPDIR/venv/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"; source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=8 MKL_NUM_THREADS=8
T="ENCSR987PNT.pooled.uniform.base=ENCSR987PNT.pooled.uniform.se ENCSR668LDD.pooled.uniform.base=ENCSR668LDD.pooled.uniform.depth0.25"
python $D/train_fit_probe.py $KIT $RUN $O/tables/eic_v1_2 $O/eval/eic_v1_2/evalset.json $D/probe $T
python $D/train_fit_probe.py $KIT $RUN $O/tables/eic_v1_2 $O/eval/eic_v1_2/evalset.json $D/probe --noclip $T
