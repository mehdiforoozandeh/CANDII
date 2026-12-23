#!/bin/bash
# t434 C6 proxy job body. Runs ON Fir from the frozen kit T434C6; submitted only by
# slurm/t434/submit_proxy.sh (cruxvault/results/t434/proxy/runall.sh drives it).
#   proxy_job.sh task <kit>                  array task i (0 when not an array): predict, then score,
#                                            the i-th validation target (tools/t434/proxy.py)
#   proxy_job.sh progress <log> <min lines>  sleeps 25 min, then fails unless the log holds at least
#                                            <min lines> per-chromosome lines ("bins, ")
# Phases run in subshells, so the kit venv (python 3.10, torch) and the scorer env (python 3.11
# scipy-stack, the frozen scorer of /scratch/mforooz/t399/entry/code) never mix.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
R=/scratch/mforooz/t434/proxy
RUN=/project/def-maxwl/mforooz/ONION/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EV=/project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json
TC=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/score_cache/validation
PAVG=/scratch/mforooz/t406/pefold/pavg
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
CHROMS=chr1,chr8,chr21
echo "=== t434 C6 proxy $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
kit_env() {            # slurm/t406/submit_fair_val.sh predict's environment
  set +u; module load python/3.10.13; set -u
  virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
  source "$SLURM_TMPDIR/venv_kit/bin/activate"
  pip install -q --no-index --upgrade pip
  pip install -q --no-index -r "$KIT/requirements-fir.txt"
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
  cd "$KIT"
  source "$KIT/slurm/_kit_pin.sh"
  export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
}
scorer_env() {         # slurm/t406/submit_fair_val.sh scorer_env
  set +eu
  source /etc/profile >/dev/null 2>&1
  module load StdEnv/2023 python/3.11 scipy-stack || exit 3
  set -eu
  export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
  virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_scorer"
  source "$SLURM_TMPDIR/venv_scorer/bin/activate"
  pip install -q --no-index h5py
  case $(hostname -f) in *fir*) export EIC_CLUSTER=fir ;; *) export EIC_CLUSTER=nibi ;; esac
  cd "$KIT"
}
case "$MODE" in
  task)
    KIT=${2:?kit}
    mkdir -p "$R/pred" "$R/grid"
    ( kit_env
      python -m tools.t434.proxy predict --kit "$KIT" --run "$RUN" --tables "$TABLES" \
        --evalset "$EV" --task-id "$TASK" --chroms "$CHROMS" --out "$R/pred" )
    echo "=== predict phase done $(date -u)"
    ( scorer_env
      python -m tools.t434.proxy score --task-id "$TASK" --pred "$R/pred" --tables "$TABLES" \
        --evalset "$EV" --truth-cache "$TC" --pavg-root "$PAVG" --avg-ctl "$AVGCTL" \
        --chroms "$CHROMS" --out "$R/grid" ) ;;
  progress)
    F=${2:?log}; MIN=${3:?min lines}
    sleep 1500
    n=$(grep -c -- "bins, " "$F" 2>/dev/null || true)
    echo "PROGRESS $F: ${n:-0} per-chromosome lines (need $MIN) $(date -u)"
    [ "${n:-0}" -ge "$MIN" ] ;;
  *) echo "mode must be task or progress" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
