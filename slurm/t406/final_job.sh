#!/bin/bash
# t406 E6 job body on Nibi (final EIC model: seed runs -> fair predict -> seed average -> truth-matched
# render + MOESM2/MOESM4). Runs from the frozen code copy that cruxvault/results/t406/final/runall.sh
# puts on the cluster; never submitted by hand.
#   final_job.sh rundir <code> <kit> <src run> <blind average.h5> <out run>
#        (kit venv) the frozen tools/t399/blind_run_dir.py: ckpt config average_h5 -> the blind Average,
#        weights checked tensor by tensor; as the current entry's run t401_seed0_blindavg
#   final_job.sh avgtool <code> <kit> <final_average.py args...>   (kit venv; tools/t406/final_average.py)
#   final_job.sh avg    <code> <out> <pred_s0> <pred_s1> <pred_s2>   (array task i = i-th track)
#   final_job.sh spread <code> <out dir> <pred_s0> <pred_s1> <pred_s2>   (array task i; no truth read)
#   final_job.sh render <code> <cov> <pred> <src> <out> <avg control> <scorer>   (array task i)
#        = cruxvault/results/t406/truthmatched/job.sh render, verbatim (tools/t406/truthmatched.py run)
# Fair predict and collect use the FP job body (slurm/t406/submit_fair_val.sh predict / collect).
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}; CODE=${2:?code}; shift 2
TASK=${SLURM_ARRAY_TASK_ID:-0}
echo "=== t406 E6 $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
scorer_env() {          # = submit_fair_val.sh scorer_env
  set +eu
  source /etc/profile >/dev/null 2>&1
  module load StdEnv/2023 python/3.11 scipy-stack || exit 3
  set -eu
  export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
  virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv"
  source "$SLURM_TMPDIR/venv/bin/activate"
  pip install -q --no-index h5py
  case $(hostname -f) in *fir*) export EIC_CLUSTER=fir ;; *) export EIC_CLUSTER=nibi ;; esac
}
case "$MODE" in
  rundir)
    KIT=${1:?kit}; SRC=${2:?src}; AVG=${3:?avg}; OUT=${4:?out}
    set +u; module load python/3.10.13; set -u
    virtualenv -q --no-download "$SLURM_TMPDIR/venv"
    source "$SLURM_TMPDIR/venv/bin/activate"
    pip install -q --no-index --upgrade pip
    pip install -q --no-index -r "$KIT/requirements-fir.txt"
    pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
    python /scratch/mforooz/t399/entry/code/tools/t399/blind_run_dir.py --src "$SRC" --average "$AVG" --out "$OUT" ;;
  avgtool)
    KIT=${1:?kit}; shift
    set +u; module load python/3.10.13; set -u
    virtualenv -q --no-download "$SLURM_TMPDIR/venv"
    source "$SLURM_TMPDIR/venv/bin/activate"
    pip install -q --no-index --upgrade pip
    pip install -q --no-index -r "$KIT/requirements-fir.txt"
    pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
    cd "$KIT"; source "$KIT/slurm/_kit_pin.sh"
    export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    for step in "$@"; do eval "python $CODE/tools/t406/final_average.py $step --kit $KIT"; done ;;
  avg)
    OUT=${1:?out}; shift
    scorer_env; cd "$CODE"; export PYTHONPATH="$CODE"
    python -m tools.t406.final_avg run --pred "$@" --out "$OUT" --task-id "$TASK" ;;
  spread)
    OUT=${1:?out}; shift
    scorer_env; cd "$CODE"; export PYTHONPATH="$CODE"
    T=$(ls "$1/done" | sed 's/\.json$//' | sort | sed -n "$((TASK + 1))p")
    python -m tools.t406.final_avg spread --pred "$@" --track "$T" --out "$OUT/$T.json" ;;
  render)
    COV=${1:?}; PRED=${2:?}; SRC=${3:?}; OUT=${4:?}; AVG=${5:?}; SCORER=${6:?}
    scorer_env; cd "$CODE"; export PYTHONPATH="$CODE"
    python -m tools.t406.truthmatched run --cov "$COV" --pred "$PRED" --src "$SRC" --out "$OUT" \
      --avg "$AVG" --scorer "$SCORER" --task-id "$TASK" ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
