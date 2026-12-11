#!/bin/bash
# t406 FP job body: the EIC-fair protocol (tools/t406/fair_protocol.py). Used on Fir by
# cruxvault/results/t406/fair/runall.sh (validation) and on Nibi by slurm/t406/submit_fair_blind.sh
# (blind); never submitted by hand.
#   sbatch [--array=0-<n-1>%12] submit_fair_val.sh predict <code dir> <kit dir> [fair_protocol predict args]
#   sbatch --array=0-<n-1>%12 submit_fair_val.sh score <code dir> <scorer root> <validation|blind> <pred> <cov> <out>
#   sbatch submit_fair_val.sh collect <code dir> <scorer root> <validation|blind> <out>
# The array task id is the row of the targets sorted by track: the predict task's --task-id and the
# (task id + 1)-th data row of the covariates TSV (`fair_protocol cov` sorts by track), so a score
# array with --dependency=aftercorr scores the target its predict task wrote.
#   predict: the kit's own venv and pin (as $KIT/slurm/minicandi/predict.sh)
#   score:   the scorer environment of tools/t399/run_score.sh (python 3.11 scipy-stack + h5py);
#            validation = score_ext.py run --board validation (as run_score.sh submit);
#            blind = fair_protocol score-raw (MOESM2 and MOESM4 on the raw track, no QN)
#   collect: score_ext.py collect; blind also relabel-moesm4 (kind qn -> raw) and board_stats.py (scope all_published is the headline)
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}; CODE=${2:?code dir}; shift 2
TASK=${SLURM_ARRAY_TASK_ID:-0}
echo "=== t406 FP $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
scorer_env() {
  set +eu                  # /etc/profile and module are not nounset/errexit-clean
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
  predict)
    KIT=${1:?kit dir}; shift
    set +u; module load python/3.10.13; set -u
    virtualenv -q --no-download "$SLURM_TMPDIR/venv"
    source "$SLURM_TMPDIR/venv/bin/activate"
    pip install -q --no-index --upgrade pip
    pip install -q --no-index -r "$KIT/requirements-fir.txt"
    pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
    cd "$KIT"
    source "$KIT/slurm/_kit_pin.sh"
    export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    python "$CODE/tools/t406/fair_protocol.py" predict --kit "$KIT" --task-id "$TASK" "$@" ;;
  score)
    SCORER=${1:?scorer}; BOARD=${2:?board}; PRED=${3:?pred}; COV=${4:?cov}; OUT=${5:?out}
    T=$(awk -F'\t' -v n=$((TASK + 2)) 'NR==n{print $1}' "$COV")
    [ -n "$T" ] || { echo "no covariates row for task $TASK" >&2; exit 2; }
    scorer_env
    case "$BOARD" in
      validation) python "$SCORER/tools/t399/score_ext.py" run --pred "$PRED" --cov "$COV" \
                    --track "$T" --out "$OUT" --board validation ;;
      blind) python "$CODE/tools/t406/fair_protocol.py" score-raw --scorer "$SCORER" \
               --pred "$PRED" --cov "$COV" --track "$T" --out "$OUT" ;;
      *) echo "board must be validation or blind" >&2; exit 2 ;;
    esac ;;
  collect)
    SCORER=${1:?scorer}; BOARD=${2:?board}; OUT=${3:?out}
    scorer_env
    python "$SCORER/tools/t399/score_ext.py" collect --out "$OUT" --board "$BOARD"
    if [ "$BOARD" = blind ]; then
      python "$CODE/tools/t406/fair_protocol.py" relabel-moesm4 --out "$OUT"
      python "$SCORER/tools/t399/board_stats.py" "$SCORER" "$OUT"
    fi ;;
  *) echo "mode must be predict, score or collect" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
