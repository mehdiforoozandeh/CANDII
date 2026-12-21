#!/bin/bash
# t434 C11: Avocado on the ICC board (plan I9), the jobs before the rival store. CPU only. Runs on
# the laptop from any directory; called by cruxvault/results/t434/rivals/avocado/runall.sh, never
# by hand. Every call: refuse a name already in JOBS.tsv; `python -m tools.t434.budget gate --add
# <cap>` (the budget STOP); sbatch on Fir over `ssh -o BatchMode=yes`; one JOBS.tsv row (plan I6);
# print the job id. DRY_RUN=1 prints the remote command and submits nothing.
#
#   rival_avocado.sh probe
#       job t434_avocado_probe: the position panel (competitors/avocado/icc/icc.py panel), then
#       train.py --smoke-steps $SMOKE (no checkpoint; the log prints steps/epoch and steps/s).
#       16 CPUs, 64000M, 3 h; ledger cap 48 (the limit).
#   rival_avocado.sh train <cpus> <hours> <epochs> <cap>
#       job t434_avocado_train: train.py --mode shared on the panel, <epochs> epochs, no selection;
#       --max-hours = <hours> - 0.5 (a cut run leaves a .partial; the checkpoint is not written).
#       <cpus> CPUs at 4000M each.
#   rival_avocado.sh predict [<train job id to wait on>]
#       job t434_avocado_predict: icc.py predict -> $R/pred/<target>.npz (the rival store's input).
#       16 CPUs, 64000M, 4 h; ledger cap 24.
# The store and metric jobs are slurm/t434/rival_score.sh (store|metrics avocado), kit T434C11.
#
# Fir paths: R=/scratch/mforooz/t434/rivals/avocado/{panel,ckpt,pred,logs}. Identity run: the t408
# train-only seed 0 (as rival_score.sh; its checkpoint is never read). ssh exit 69 or 255: the
# tunnel is down; run `hpc up fir`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
# T434_RIVAL_* variables point this script at another table version (cruxvault/results/t434/final/
# RIVALS_REBUILD.md); the defaults are the eic_v1_3 board.
PFX=${T434_RIVAL_PREFIX:-t434_}
KIT=${T434_RIVAL_KITDIR:-/project/def-maxwl/mforooz/onion_kit/T434C11}
O=/project/def-maxwl/mforooz/ONION
EV=${T434_RIVAL_EV:-$O/eval/eic_v1_3/evalset.json}
RUN=${T434_RIVAL_RUN:-$O/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0}
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --export=ALL --nice=100 --exclude=$EXCL"
R=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/avocado
LEDGER=$REPO/${T434_RIVAL_LEDGERS:-cruxvault/results/t434/rivals}/avocado/JOBS.tsv
ICC="$KIT/slurm/onion_kit/run.sh $KIT competitors/avocado/icc/icc.py"
SMOKE=${T434_C11_SMOKE:-40}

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
submit() {  # name cpus mem time cap sbatch-tail
  local name=$1 cpus=$2 mem=$3 tl=$4 cap=$5 tail=$6
  if recorded "$name"; then echo "refused: $name is already in $LEDGER" >&2; exit 1; fi
  # OMP and torch threads = the allocation (a CPU node has more cores than the job holds)
  local cmd="mkdir -p $R/logs $R/ckpt && export OMP_NUM_THREADS=$cpus MKL_NUM_THREADS=$cpus && \
sbatch --parsable $SB --job-name=$name --cpus-per-task=$cpus --mem=$mem --time=$tl \
--output=$R/logs/%x_%j.out $tail"
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "$cmd" >&2; echo "DRY_$name"; return; fi
  gate "$cap" || { echo "budget gate refused $name (+$cap CPU-h)" >&2; exit 1; }
  local j
  j=$(remote "$cmd")
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$cpus" "$tl" "$cap"
  echo "$j"
}

MODE=${1:?usage: rival_avocado.sh probe|train|predict ...}
shift
case "$MODE" in
  probe)
    submit ${PFX}avocado_probe 16 64000M 3:00:00 48 \
      "$ICC probe --run $RUN --evalset $EV --panel $R/panel --out $R/ckpt/probe.pt \
--smoke-steps $SMOKE --eval-every 100000" ;;
  train)
    CPUS=${1:?cpus}; HRS=${2:?hours}; EP=${3:?epochs}; CAP=${4:?cap}
    [[ "$CPUS" =~ ^[0-9]+$ && "$HRS" =~ ^[0-9]+$ && "$EP" =~ ^[0-9]+$ ]] || { echo "cpus, hours, epochs: integers" >&2; exit 2; }
    MAXH=$(awk -v h="$HRS" 'BEGIN{printf "%.1f", h - 0.5}')
    submit ${PFX}avocado_train "$CPUS" "$((CPUS * 4000))M" "$HRS:00:00" "$CAP" \
      "$ICC train --panel $R/panel --out $R/ckpt/avocado.pt --epochs $EP --max-hours $MAXH \
--eval-every 250 --log $R/logs/train.jsonl" ;;
  predict)
    DEP=""; [ -n "${1:-}" ] && DEP="--dependency=afterok:$1 --kill-on-invalid-dep=yes"
    submit ${PFX}avocado_predict 16 64000M 4:00:00 24 \
      "$DEP $ICC predict --run $RUN --evalset $EV --panel $R/panel --ckpt $R/ckpt/avocado.pt \
--out $R/pred" ;;
  *) echo "mode must be probe, train or predict" >&2; exit 2 ;;
esac
