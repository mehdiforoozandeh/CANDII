#!/bin/bash
# t434 C18 job body (fork 6 smooth arm). Runs ON Fir from the frozen arms kit T434C15b (no code change
# in C18 runs on Fir); copied to Fir and submitted only by runall.sh in this folder. It is the task mode
# of slurm/t434/arms_job.sh with --ensemble geometric and no per-seed cores.
#   smooth_job.sh task <kit> <grid dir>      array task i: score the i-th target of targets.tsv on the
#                                            3-seed geometric-mean core (tools/t434/arms.py score)
#   smooth_job.sh progress <log> <min lines> sleeps 20 min, then fails unless the log holds at least
#                                            <min lines> "rendered " lines
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
W=/scratch/mforooz/t434/arms
STORE=/scratch/mforooz/t434/cores
RUN=base_mm_nd_trainonly
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
TC=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/score_cache/validation
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
PAVG=/scratch/mforooz/t406/pefold/pavg
CHROMS=chr1,chr8,chr21
echo "=== t434 C18 smooth $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
case "$MODE" in
  task)
    KIT=${2:?kit}; GD=${3:?grid dir under $W}
    mkdir -p "$W/$GD"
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
    python -m tools.t434.arms score --task-id "$TASK" --targets "$W/fork6_smooth/targets.tsv" --store "$STORE" \
      --run "$RUN" --ensemble geometric --tables "$TABLES" --truth-cache "$TC" \
      --avg-ctl "$AVGCTL" --pavg-root "$PAVG" --chroms "$CHROMS" --out "$W/$GD" ;;
  progress)
    F=${2:?log}; MIN=${3:?min lines}
    sleep 1200
    n=$(grep -c -- "rendered " "$F" 2>/dev/null || true)
    echo "PROGRESS $F: ${n:-0} rendered lines (need $MIN) $(date -u)"
    [ "${n:-0}" -ge "$MIN" ] ;;
  *) echo "mode must be task or progress" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
