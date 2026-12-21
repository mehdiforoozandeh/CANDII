#!/bin/bash
# Job body of the no-neighbor lead (t434 next). Runs on Fir; code in /scratch/mforooz/t434/next/noneighbour/code.
#   job.sh smoke                     400 windows of each arm, a 16-window run of the unchanged config,
#                                    one chr21 core per arm, smoke_check.py (exit 1 on a failed check)
#   job.sh predict <arm> <seed>      array task i: the core of target i on chr8 and chr21
#   job.sh ridge <mode> [rank]       array task i: tools.t434.nn_ridge of target i (shipped | top5 | all | lowrank;
#                                    lowrank writes to ridge/lowrank<rank>)
#   job.sh score <per> [out dir name]  array task i: score_v.py on targets i*per .. (default dir: score)
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
W=/scratch/mforooz/t434/next/noneighbour
KIT=$W/kit
O=/project/def-maxwl/mforooz/ONION
T13=$O/tables/eic_v1_3
EV=$O/eval/eic_v1_3/evalset.json
AVG=/scratch/mforooz/t434/aux/eic_v1_3_nd_average.h5
TG=$W/code/targets.tsv
ARMS="lxs lossbal lxsbal"
echo "=== t434 noneighbour $* job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
T0=$(date +%s)
kit_env() {
  set +u; module load python/3.10.13; set -u
  virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
  source "$SLURM_TMPDIR/venv_kit/bin/activate"
  pip install -q --no-index --upgrade pip
  pip install -q --no-index -r "$KIT/requirements-fir.txt"
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
  cd "$KIT"
  source "$KIT/slurm/_kit_pin.sh"
  export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
  echo "TIMING env s=$(($(date +%s) - T0))"
}
core() {  # core <run dir> <store> <chroms> <task>
  python -m tools.t434.core predict --kit "$KIT" --run "$1" --tables "$T13" --evalset "$EV" \
    --split val --targets "$TG" --task-id "$4" --chroms "$3" --out "$2"
}
case "$MODE" in
  smoke)
    S=$W/smoke; ST=${2:?index of the smoke target}
    kit_env
    WK=$(( ${SLURM_CPUS_PER_TASK:-1} - 1 ))
    mkdir -p "$S/runs/base/seed0"
    [ -f "$S/runs/base/seed0/DONE" ] || python tools/minicandi/train.py \
      --config "$KIT/tools/minicandi/configs/t434/base_mm_nd_trainonly.json" --tables "$T13" \
      --seed 0 --out "$S/runs/base/seed0" --device cpu --workers "$WK" --max-windows 16 --log-every 1
    for V in $ARMS; do
      mkdir -p "$S/runs/$V/seed0"
      [ -f "$S/runs/$V/seed0/DONE" ] || python tools/minicandi/train.py --config "$W/code/configs/$V.json" \
        --tables "$T13" --seed 0 --out "$S/runs/$V/seed0" --device cpu --workers "$WK" --max-windows 400
      echo "TIMING train $V s=$(($(date +%s) - T0))"
      core "$S/runs/$V/seed0" "$S/cores" chr21 "$ST"
      echo "TIMING core $V s=$(($(date +%s) - T0))"
    done
    python "$W/code/smoke_check.py" "$S" "$ST" $ARMS ;;
  predict)
    V=${2:?arm}; SEED=${3:?seed}
    R=$W/runs/$V/seed$SEED
    [ -f "$R/DONE" ] && [ ! -f "$R/CAPPED" ] || { echo "$R is not finished"; exit 1; }
    kit_env
    core "$R" "$W/cores" chr8,chr21 "$TASK" ;;
  ridge)
    M=${2:?mode}
    set +eu
    source /etc/profile >/dev/null 2>&1
    module load StdEnv/2023 python/3.11 scipy-stack || exit 3
    set -eu
    export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_ridge"
    source "$SLURM_TMPDIR/venv_ridge/bin/activate"
    pip install -q --no-index h5py
    cd "$KIT"
    python -m tools.t434.nn_ridge --mode "$M" --targets "$TG" --task-id "$TASK" \
      --tables "$T13/measurements.tsv" --average "$AVG" --chroms chr8,chr21 \
      --ontology "$KIT/cruxvault/results/t409/ontology.tsv" --rank "${3:-3}" \
      --out "$W/ridge/$M$([ "$M" = lowrank ] && echo "${3:-3}" || true)" ;;
  score)
    PER=${2:?per}
    kit_env
    mapfile -t ALL < <(tail -n +2 "$TG" | cut -f1)
    python "$W/code/score_v.py" "$KIT" "$W/${3:-score}" "${ALL[@]:$((TASK * PER)):$PER}" ;;
  *) echo "mode must be smoke, predict, ridge or score" >&2; exit 2 ;;
esac
echo "=== done $(date -u) total s=$(($(date +%s) - T0))"
