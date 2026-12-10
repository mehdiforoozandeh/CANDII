#!/bin/bash
# t406 E5 job body (tools/t406/truthmatched.py). Runs from the frozen code copy that runall.sh puts on
# the cluster; never submitted by hand.
#   job.sh avgsum <code>                                  (Fir) the sum-only class-average control
#   job.sh check  <code> <cov> <pred> <src> <out>         (Nibi) array task i: fair re-conversion of CHECK[i]
#   job.sh render <code> <cov> <pred> <src> <out> <avg> <scorer>   (Nibi) array task i: render + MOESM2/4
# The scorer environment is slurm/t406/submit_fair_val.sh's scorer_env, verbatim.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}; CODE=${2:?code}; shift 2
TASK=${SLURM_ARRAY_TASK_ID:-0}
CHECK=(C05M17 C06M16 C12M02 C12M01)      # broad, narrow, DNase-seq, ATAC-seq
echo "=== t406 E5 $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install -q --no-index h5py
case $(hostname -f) in *fir*) export EIC_CLUSTER=fir ;; *) export EIC_CLUSTER=nibi ;; esac
cd "$CODE"
export PYTHONPATH="$CODE"
case "$MODE" in
  avgsum)
    python -m tools.t406.truthmatched avg-sum --src /scratch/mforooz/t406/F3/avg_control.h5 \
      --out /scratch/mforooz/t406/E5/avg_sum.h5
    md5sum /scratch/mforooz/t406/E5/avg_sum.h5 > /scratch/mforooz/t406/E5/avg_sum.h5.md5 ;;
  check)
    COV=${1:?}; PRED=${2:?}; SRC=${3:?}; OUT=${4:?}
    python -m tools.t406.truthmatched run --check-only --cov "$COV" --pred "$PRED" --src "$SRC" \
      --out "$OUT" --track "${CHECK[$TASK]}" ;;
  render)
    COV=${1:?}; PRED=${2:?}; SRC=${3:?}; OUT=${4:?}; AVG=${5:?}; SCORER=${6:?}
    python -m tools.t406.truthmatched run --cov "$COV" --pred "$PRED" --src "$SRC" --out "$OUT" \
      --avg "$AVG" --scorer "$SCORER" --task-id "$TASK" ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
