#!/bin/bash
# t434 C21 job body for the enrichment-strength arm. Runs ON Fir from a frozen kit; submitted only
# by this folder's runall.sh. It is slurm/t434/arms_job.sh with the run name taken from an argument:
# that file hard-codes RUN=base_mm_nd_trainonly and C21 does not own it (decision D2 of ../fork13
# style; see DECISIONS.md D1).
#
#   strength_arms_job.sh task <kit> <run> <grid dir> [seeds]
#       array task i (0 when not an array): score the i-th target of $W/targets.tsv
#       (tools.t434.arms score) for <run>; seeds e.g. 0,1,2 adds each seed's own core.
#   strength_arms_job.sh mean <kit> <run> <seeds>
#       tools.t434.core mean --rule arithmetic over <seeds> of <run> (one member is allowed;
#       DECISIONS.md D4). h5py and numpy only, so the scorer environment is enough.
#   strength_arms_job.sh progress <log> <min lines>
#       sleeps 25 min, then fails unless the log holds at least <min lines> "rendered " lines.
#   strength_arms_job.sh tail <log>
#       sleeps 25 min, then prints the log's last 3 lines; fails on a Traceback or an empty log.
#       The cheap first-30-minute check of a job whose log has no line to count (the ICC shards).
# Scorer env only (python 3.11 scipy-stack, as slurm/t434/arms_job.sh); no torch.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
W=/scratch/mforooz/t434/fork5_strength_scores
STORE=/scratch/mforooz/t434/cores
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
TC=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/score_cache/validation
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
PAVG=/scratch/mforooz/t406/pefold/pavg
CHROMS=chr1,chr8,chr21
echo "=== t434 C21 strength arms $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"

scorer_env() {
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
    KIT=${2:?kit}; RUN=${3:?run}; GD=${4:?grid dir under $W}; SEEDS=${5:-}
    mkdir -p "$W/$GD"
    scorer_env
    python -m tools.t434.arms score --task-id "$TASK" --targets "$W/targets.tsv" --store "$STORE" \
      --run "$RUN" --ensemble arithmetic --seeds "$SEEDS" --tables "$TABLES" --truth-cache "$TC" \
      --avg-ctl "$AVGCTL" --pavg-root "$PAVG" --chroms "$CHROMS" --out "$W/$GD" ;;
  mean)
    KIT=${2:?kit}; RUN=${3:?run}; SEEDS=${4:?seeds}
    scorer_env
    python -m tools.t434.core mean --store "$STORE" --run "$RUN" --seeds "$SEEDS" \
      --split val --rule arithmetic ;;
  progress)
    F=${2:?log}; MIN=${3:?min lines}
    sleep 1500
    n=$(grep -c -- "rendered " "$F" 2>/dev/null || true)
    echo "PROGRESS $F: ${n:-0} rendered lines (need $MIN) $(date -u)"
    [ "${n:-0}" -ge "$MIN" ] ;;
  tail)
    F=${2:?log}
    sleep 1500
    echo "TAIL $F $(date -u)"
    [ -s "$F" ] || { echo "$F is empty or absent after 25 min" >&2; exit 1; }
    command tail -3 "$F"
    if grep -q Traceback "$F"; then echo "Traceback in $F" >&2; exit 1; fi ;;
  *) echo "mode must be task, mean, progress or tail" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
