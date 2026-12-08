#!/bin/bash
#SBATCH --job-name=t412-synthgen
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=/project/compbio-lab/mfa76/slurm-logs/%x-%j.out
# Solar CPU job: generate a synthetic tables dir (tools/t412/synthgen.py; design in SYNTHGEN.md).
# Submit from the repo root on Solar:
#   OUT=/project/compbio-lab/mfa76/t412/data/synth_v1 N_CELLS=32 sbatch tools/t412/synthgen_job.sh
# Every knob is an env var (exported in the shell, then plain `sbatch`; never `--export=...,a,b`).
set -euo pipefail
REPO=${REPO:-$SLURM_SUBMIT_DIR}
DATA=${DATA:-/project/compbio-lab/mfa76/t412/data}
PY=${PY:-/project/compbio-lab/mfa76/t412/venv/bin/python}     # needs numpy, h5py, torch
GENOME=${GENOME:-$DATA/genome}
COV=${COV:-$DATA/tables/eic_v1_3_1/covariates.json}
WITHHELD=${WITHHELD:-$DATA/tables/eic_v1_3_1/withheld.tsv}
OUT=${OUT:?set OUT to the output root}
NAME=${NAME:-synth}
N_CELLS=${N_CELLS:-32}
VIEWS=${VIEWS:-2}
N_EXTRA=${N_EXTRA:-3}
ARMS=${ARMS:-}
SEED=${SEED:-0}
PRIORS=${PRIORS:-}
export PYTHONPATH=$REPO/src:$REPO/tools
EXTRA=()
[[ -n "$PRIORS" ]] && EXTRA+=(--priors "$PRIORS")
[[ -f "$WITHHELD" ]] && EXTRA+=(--withheld "$WITHHELD")
echo "host $(hostname) start $(date -Is) out $OUT"
$PY "$REPO/tools/t412/synthgen.py" generate --genome "$GENOME" --covariates "$COV" --out "$OUT" \
    --name "$NAME" --n-cells "$N_CELLS" --views "$VIEWS" --n-extra "$N_EXTRA" --arms "$ARMS" \
    --seed "$SEED" --workers "${SLURM_CPUS_PER_TASK:-1}" --dry-run
$PY "$REPO/tools/t412/synthgen.py" generate --genome "$GENOME" --covariates "$COV" --out "$OUT" \
    --name "$NAME" --n-cells "$N_CELLS" --views "$VIEWS" --n-extra "$N_EXTRA" --arms "$ARMS" \
    --seed "$SEED" --workers "${SLURM_CPUS_PER_TASK:-1}" "${EXTRA[@]}"
# the Average over the synthetic training tracks (used for synthetic-only training)
$PY "$REPO/tools/t412/synthgen.py" average --tables "$OUT/tables/$NAME" \
    --out "$OUT/aux/${NAME}_average.h5"
du -sh "$OUT/measurements" || true
echo "done $(date -Is)"
