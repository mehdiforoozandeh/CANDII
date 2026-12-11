#!/bin/bash
# t406 PF1b job body: truths of the PE fold and of the out-of-fold fit targets, the normalized-truth
# analog and the p-value Average pool (tools/t406/pe_truth.py). Used on Fir by
# cruxvault/results/t406/pefold_truth/runall.sh; never submitted by hand.
#   sbatch [--array=...] submit_pefold_truth.sh <mode> <code dir> [pe_truth args]
# <mode> is a pe_truth subcommand (truth, pavg, norm, check, index), or `smoke <assay> <track>`
# (check --what format, then pavg of <assay> and norm of <track>, both timed in the log). <code dir> is the chunk's frozen code copy; its
# root holds HOLDOUT_EXPERIMENTS.txt and assignment.tsv. Environment: the scorer environment of
# slurm/t406/submit_fair_val.sh (function scorer_env): python 3.11 scipy-stack + h5py.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}; CODE=${2:?code dir}; shift 2
echo "=== t406 PF1b $MODE job ${SLURM_JOB_ID:-local} task ${SLURM_ARRAY_TASK_ID:-none} host=$(hostname) $(date -u)"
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
scorer_env
cd "$CODE"
L=(--holdout "$CODE/HOLDOUT_EXPERIMENTS.txt" --assignment "$CODE/assignment.tsv")
case "$MODE" in
  smoke)
    python -m tools.t406.pe_truth check --what format "${L[@]}"
    python -m tools.t406.pe_truth pavg "${L[@]}" --assay "${1:?assay}"
    python -m tools.t406.pe_truth norm "${L[@]}" --track "${2:?track}" ;;
  truth|pavg|norm|check|index)
    python -m tools.t406.pe_truth "$MODE" "${L[@]}" "$@" ;;
  *) echo "mode must be smoke, truth, pavg, norm, check or index" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
