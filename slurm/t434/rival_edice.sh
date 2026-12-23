#!/bin/bash
# t434 C12: eDICE on the ICC board (plan I9). Submits the eDICE jobs on Fir, CPU only; the store
# and metric jobs go through slurm/t434/rival_score.sh (rival "edice", kit T434C12). Runs on the
# laptop; called by cruxvault/results/t434/rivals/edice/runall.sh, never by hand. Every call:
# refuse a name already in JOBS.tsv; `python -m tools.t434.budget gate --add <cap>` (the budget
# STOP); sbatch over `ssh -o BatchMode=yes`; one JOBS.tsv row (plan I6); print the job id.
# DRY_RUN=1 prints the remote command and submits nothing.
#
#   rival_edice.sh probe                job t434_edice_probe: panel (8 forked readers), 1,000
#                                       training steps, one timed prediction position -> probe.json.
#                                       8 CPUs, 32000M, 4 h; ledger cap 32 (the limit).
#   rival_edice.sh train <steps> <h>    job t434_edice_train: resume the probe's checkpoint to
#                                       <steps> steps; 8 CPUs, 32000M, <h> hours; cap 8 x h.
#   rival_edice.sh predict <h> [<dep>]  job t434_edice_predict (afterok on a LIVE <dep>): every
#                                       target on every position -> pred/; cap 8 x h.
#
# Fir paths: R=/scratch/mforooz/t434/rivals/edice/{work,pred,fit.json,store,score,logs}.
# Identity run: the t408 train-only seed 0, as for the Average (C10 D2); its checkpoint is never read.
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
# T434_RIVAL_* variables point this script at another table version (cruxvault/results/t434/final/
# RIVALS_REBUILD.md); the defaults are the eic_v1_3 board.
PFX=${T434_RIVAL_PREFIX:-t434_}
KIT=${T434_RIVAL_KITDIR:-/project/def-maxwl/mforooz/onion_kit/T434C12}
O=/project/def-maxwl/mforooz/ONION
EV=${T434_RIVAL_EV:-$O/eval/eic_v1_3/evalset.json}
RUN=${T434_RIVAL_RUN:-$O/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0}
R=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/edice
EXCL=fc10713,fc10715,fc30132
SB="--account=def-maxwl --gres=none --export=ALL --nice=100 --exclude=$EXCL"
LEDGER=$REPO/${T434_RIVAL_LEDGERS:-cruxvault/results/t434/rivals}/edice/JOBS.tsv
CPUS=8
MEM=32000M
SCRIPT="competitors/edice/icc/run_icc.py"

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
submit() {  # name hours cap sbatch-tail
  local name=$1 hours=$2 cap=$3 tail=$4 tl="$2:00:00"
  if recorded "$name"; then echo "refused: $name is already in $LEDGER" >&2; exit 1; fi
  local cmd="mkdir -p $R/logs && export OMP_NUM_THREADS=$CPUS && sbatch --parsable $SB \
--job-name=$name --cpus-per-task=$CPUS --mem=$MEM --time=$tl --output=$R/logs/%x_%j.out $tail"
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "$cmd" >&2; echo "DRY_$name"; return; fi
  gate "$cap" || { echo "budget gate refused $name (+$cap CPU-h)" >&2; exit 1; }
  local j
  j=$(remote "$cmd")
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$CPUS" "$tl" "$cap"
  echo "$j"
}
RUNPY="$KIT/slurm/onion_kit/run.sh $KIT $SCRIPT"

MODE=${1:?usage: rival_edice.sh probe|train|predict ...}
shift
case "$MODE" in
  probe)
    submit ${PFX}edice_probe 4 32 \
      "$RUNPY probe --run $RUN --evalset $EV --work $R/work --steps 1000 --workers $CPUS" ;;
  train)
    S=${1:?steps}; HR=${2:?hours}
    [[ "$S" =~ ^[0-9]+$ && "$HR" =~ ^[0-9]+$ ]] || { echo "steps and hours are integers" >&2; exit 2; }
    submit ${PFX}edice_train "$HR" $((CPUS * HR)) "$RUNPY train --work $R/work --steps $S" ;;
  predict)
    HR=${1:?hours}; DEP=""
    [ -n "${2:-}" ] && DEP="--dependency=afterok:$2 --kill-on-invalid-dep=yes"
    submit ${PFX}edice_predict "$HR" $((CPUS * HR)) \
      "$DEP $RUNPY predict --run $RUN --evalset $EV --work $R/work --out $R/pred" ;;
  *) echo "mode must be probe, train or predict" >&2; exit 2 ;;
esac
