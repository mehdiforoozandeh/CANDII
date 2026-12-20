#!/bin/bash
# Control retrain, prediction step. One array task predicts a slice of the 43 validation targets
# on chromosomes 8 and 21 from the control checkpoint, into the same core-store layout that
# tools/t434/core.py writes for every other run. Self-contained: it builds the kit environment
# once per task and then calls `core predict` once for the whole slice, so the model is loaded
# once per task instead of once per target.
#
#   sbatch --array=0-7%8 ... predict_job.sh
#
# The slice of task i is every target whose row number is congruent to i modulo NSLOT.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
W=/scratch/mforooz/t434/leads/height-shift/ctrl
RUN=$W/runs/base_mm_nd_trainonly_ctrl/seed0
TG=$W/code/targets.tsv
STORE=$W/cores
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EV=/project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json
NSLOT=8
T=${SLURM_ARRAY_TASK_ID:-0}
echo "=== t434 ctrl core slot $T of $NSLOT job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
test -s "$RUN/ckpt.pt"
test -s "$TG"
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
source "$SLURM_TMPDIR/venv_kit/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
awk -F'\t' -v t="$T" -v n="$NSLOT" 'NR==1 || (NR-2)%n==t' "$TG" > "$SLURM_TMPDIR/slot.tsv"
echo "slot targets: $(( $(wc -l < "$SLURM_TMPDIR/slot.tsv") - 1 ))"
python -m tools.t434.core predict --kit "$KIT" --run "$RUN" --tables "$TABLES" \
  --evalset "$EV" --split val --targets "$SLURM_TMPDIR/slot.tsv" --chroms chr8,chr21 \
  --out "$STORE"
echo "=== done $(date -u)"
