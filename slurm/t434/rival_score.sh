#!/bin/bash
# t434 C10 rival scorer on the ICC board (plan I9): a rival's point predictions -> an NB prediction
# store (tools/t434/rival_store.py) -> the scorer's metric phase on the 256-region confirmation set,
# same-view pass (as slurm/t408/submit.sh scored the t408 seeds). Runs on the laptop from any
# directory; called by cruxvault/results/t434/rivals/<rival>/runall.sh, never by hand. Every call:
# refuse a name already in the rival's JOBS.tsv; `python -m tools.t434.budget gate --add <cap>`
# (the budget STOP); sbatch on Fir over `ssh -o BatchMode=yes`; one JOBS.tsv row (plan I6); print
# the job id. DRY_RUN=1 prints the remote command and submits nothing.
#
#   rival_score.sh store <rival> [--average] [--pairs-from <finished rival store on Fir>]
#       job t434_<rival>_store: rival_store prepare (the Average's predictions with --average;
#       fit-dispersion; build with 8 forked pair workers). 8 CPUs, 32000M, 4 h (32 CPU-h by the limit); ledger cap 16.
#       Predictions are read from $R/pred (a non-Average rival writes them there first).
#   rival_score.sh metrics <rival> [<store job id to wait on>]
#       job t434_<rival>_metrics: slurm/onion_eval/score.sh in the metric phase, --run = the
#       identity run below, refs from eval/eic_v1_3/baselines, same-view pass on, the store kept
#       (ONION_KEEP_PRED_STORE=1: a later rival copies its pair files with --pairs-from).
#       20 CPUs, 80000M (4000 MB per core), 16 workers, 3 h (60 CPU-h by the limit); ledger cap 36:
#       expected (t408 metrics 9165867: 6420 s on 16 CPUs, MaxRSS 74 GB with 16 workers).
#
# Fir paths: R=/scratch/mforooz/t434/rivals/<rival>/{pred,fit.json,store,score,logs}. Identity run:
# the t408 train-only seed 0 (tables eic_v1_3, standard base views, the store's `run`); its
# checkpoint is never read. ssh exit 69 or 255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
# Defaults: the eic_v1_3 board. The T434_RIVAL_* variables point a call at another table version
# (cruxvault/results/t434/final/RIVALS_REBUILD.md sets them for tables eic_v1_7_acc34of34):
# KITDIR (a kit by full path), EV, BASE (reference baselines), RUN (identity run), ROOT (Fir work
# root), LEDGERS (ledger root in the repo), PREFIX (job-name prefix, so no old name is reused).
KIT=${T434_RIVAL_KITDIR:-/project/def-maxwl/mforooz/onion_kit/${T434_RIVAL_KIT:-T434C10}}
O=/project/def-maxwl/mforooz/ONION
EV=${T434_RIVAL_EV:-$O/eval/eic_v1_3/evalset.json}
BASE=${T434_RIVAL_BASE:-$O/eval/eic_v1_3/baselines}
RUN=${T434_RIVAL_RUN:-$O/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0}
PREFIX=${T434_RIVAL_PREFIX:-t434_}
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --export=ALL --nice=100 --exclude=$EXCL"

MODE=${1:?usage: rival_score.sh store|metrics <rival> ...}
RIVAL=${2:?rival name}
shift 2
[[ "$RIVAL" =~ ^[a-z0-9_]+$ ]] || { echo "rival name must be [a-z0-9_]+" >&2; exit 2; }
R=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/$RIVAL
LEDGER=$REPO/${T434_RIVAL_LEDGERS:-cruxvault/results/t434/rivals}/$RIVAL/JOBS.tsv

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
recorded() { [ -f "$LEDGER" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{f=1} END{exit !f}' "$LEDGER"; }
gate() { (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$1") >&2; }
record() {  # name job_id cpus time cap
  mkdir -p "$(dirname "$LEDGER")"
  [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf '%s\tfir\t%s\t\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
}
submit() {  # name cpus mem time cap env-prefix sbatch-tail
  local name=$1 cpus=$2 mem=$3 tl=$4 cap=$5 envs=$6 tail=$7
  if recorded "$name"; then echo "refused: $name is already in $LEDGER" >&2; exit 1; fi
  local cmd="mkdir -p $R/logs && $envs sbatch --parsable $SB --job-name=$name --cpus-per-task=$cpus \
--mem=$mem --time=$tl --output=$R/logs/%x_%j.out $tail"
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "$cmd" >&2; echo "DRY_$name"; return; fi
  gate "$cap" || { echo "budget gate refused $name (+$cap CPU-h)" >&2; exit 1; }
  local j
  j=$(remote "$cmd")
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$cpus" "$tl" "$cap"
  echo "$j"
}

case "$MODE" in
  store)
    ARGS=""
    while [ $# -gt 0 ]; do
      case "$1" in
        --average) ARGS="$ARGS --average"; shift ;;
        --pairs-from) ARGS="$ARGS --pairs-from ${2:?store}"; shift 2 ;;
        *) echo "unknown store option $1" >&2; exit 2 ;;
      esac
    done
    # OMP 1: the pair workers fork; no OpenMP pool may start before the fork
    # T434_RIVAL_STORE_TIME / _CAP: a longer limit for a larger evaluation set (cap = 8 x hours)
    submit "${PREFIX}${RIVAL}_store" 8 32000M "${T434_RIVAL_STORE_TIME:-4:00:00}" "${T434_RIVAL_STORE_CAP:-16}" "export OMP_NUM_THREADS=1 &&" \
      "$KIT/slurm/onion_kit/run.sh $KIT -m tools.t434.rival_store prepare$ARGS --pred $R/pred \
--run $RUN --evalset $EV --dispersion $R/fit.json --out $R/store --workers 8" ;;
  metrics)
    DEP=""; [ -n "${1:-}" ] && DEP="--dependency=afterok:$1 --kill-on-invalid-dep=yes"
    submit "${PREFIX}${RIVAL}_metrics" 20 80000M 3:00:00 36 \
      "export ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$R/store ONION_REFS_FROM=$BASE \
ONION_SCORE_SAME_VIEW=1 ONION_KEEP_PRED_STORE=1 ONION_SCORE_WORKERS=16 ONION_STAGE=1 &&" \
      "$DEP $KIT/slurm/onion_eval/score.sh $KIT $EV $R/score run $RUN" ;;
  *) echo "mode must be store or metrics" >&2; exit 2 ;;
esac
