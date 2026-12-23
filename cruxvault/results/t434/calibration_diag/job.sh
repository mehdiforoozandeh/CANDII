#!/bin/bash
# Calibration diagnosis: per-bin statistics of the kept prediction stores (read-only), on Fir.
# Submitted by hand (see JOBS.tsv); run from /scratch/mforooz/t434/calibration_diag.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30     # only for its pinned requirements files
W=/scratch/mforooz/t434/calibration_diag
SRC=/scratch/mforooz/onion/pred_store/runs_t434/base_mm_nd_trainonly/same_view
echo "=== calibration_diag job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index numpy scipy h5py
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  MKL_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1
python "$W/diag_bins.py" run \
  --evalset /project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json \
  --fits /scratch/mforooz/t434/fork13/base_s0/fits.json \
  --store seed0=$SRC/seed0 --store seed1=$SRC/seed1 --store seed2=$SRC/seed2 \
  --store ens3=/scratch/mforooz/t434/icc_recipe/ens3 \
  --out "$W/out" --workers "${SLURM_CPUS_PER_TASK:-8}" ${LIMIT:+--limit $LIMIT}
echo "=== done $(date -u)"
