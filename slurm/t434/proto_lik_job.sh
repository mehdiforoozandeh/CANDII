#!/bin/bash
# t434 next/proto_lik job body. Runs ON Fir from the scratch kit /scratch/mforooz/t434/proto/lik/kit;
# submitted only by slurm/t434/submit_proto_lik.sh. Every path is an argument.
#
#   proto_lik_job.sh dump <kit> <run dir> <evalset.json> <out npz> [prediction store]
#       `python -m tools.t434.proto_lik dump` (one forward pass per window; skip if <out> exists)
#   proto_lik_job.sh eval <kit> <args of tools.t434.proto_lik ...>
#       any other command of the tool (no model is built)
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode dump|eval}
KIT=${2:?kit}
shift 2
echo "=== t434 proto_lik $MODE job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
source "$SLURM_TMPDIR/venv_kit/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONPATH="$KIT/src:$KIT"
T="${SLURM_CPUS_PER_TASK:-1}"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="$T" OPENBLAS_NUM_THREADS="$T" \
  FLEXIBLAS_NUM_THREADS="$T" MKL_NUM_THREADS="$T" OMP_WAIT_POLICY=PASSIVE
case "$MODE" in
  dump)
    RUN=${1:?run dir}; EV=${2:?evalset}; OUT=${3:?out npz}; STORE=${4:-}
    [ -s "$RUN/ckpt.pt" ] || { echo "$RUN: no ckpt.pt (training not finished)" >&2; exit 2; }
    if [ -s "$OUT" ]; then echo "skip: $OUT exists"; else
      python -m tools.t434.proto_lik dump --run "$RUN" --evalset "$EV" --out "$OUT" \
        ${STORE:+--pred-store "$STORE"}; fi ;;
  eval)
    # the arguments are one or more commands of the tool, separated by a literal "+++"
    CMD=()
    for x in "$@" "+++"; do
      if [ "$x" = "+++" ]; then
        [ ${#CMD[@]} -eq 0 ] || python -m tools.t434.proto_lik "${CMD[@]}"
        CMD=()
      else CMD+=("$x"); fi
    done ;;
  *) echo "mode must be dump or eval" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
