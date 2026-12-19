#!/bin/bash
# t434 C6 proxy submitter. Runs on the laptop from the repository root's checkout; called by
# cruxvault/results/t434/proxy/runall.sh, never by hand. Every call: refuse a name already in
# JOBS.tsv; `python -m tools.t434.budget gate --add <cap>` (the budget STOP); sbatch on Fir over
# `ssh -o BatchMode=yes`; append one JOBS.tsv row (plan I6); print the job id.
#
#   submit_proxy.sh probe                        array task 0 only: 8 CPUs, 32000M, 3 h (cap 24)
#   submit_proxy.sh array <n targets> <cap>      tasks 1..n-1, %12, 8 CPUs, 32000M, 3 h
#   submit_proxy.sh progress <name> <watched job name> <job id> <task>
#                                                25-min progress check of <job id>_<task> (cap 1)
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/T434C6
R=/scratch/mforooz/t434/proxy
LEDGER=$REPO/cruxvault/results/t434/proxy/JOBS.tsv
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --export=ALL --exclude=$EXCL"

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
record() {  # name job_id array cpus time cap
  [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "$6" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
}
submit() {  # name array cpus mem time cap [extra sbatch args] -- job args
  local name=$1 arr=$2 cpus=$3 mem=$4 tl=$5 cap=$6; shift 6
  local extra=()
  while [ $# -gt 0 ] && [ "$1" != -- ]; do extra+=("$1"); shift; done
  shift
  if recorded "$name"; then echo "refused: $name is already in $LEDGER" >&2; exit 1; fi
  gate "$cap" || { echo "budget gate refused $name (+$cap CPU-h)" >&2; exit 1; }
  local a=""; [ "$arr" != - ] && a="--array=$arr"
  local out="$R/logs/%x_%j.out"; [ "$arr" != - ] && out="$R/logs/%x_%A_%a.out"
  local j
  j=$(remote "mkdir -p $R/logs && sbatch --parsable $SB --job-name=$name $a --cpus-per-task=$cpus \
      --mem=$mem --time=$tl ${extra[*]:-} --output=$out $KIT/slurm/t434/proxy_job.sh $*")
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$arr" "$cpus" "$tl" "$cap"
  echo "$j"
}

MODE=${1:?mode}
case "$MODE" in
  probe)
    submit t434_proxy_probe 0 8 32000M 3:00:00 24 -- task "$KIT" ;;
  array)
    N=${2:?n targets}; CAP=${3:?cap}
    submit t434_proxy 1-$((N - 1))%12 8 32000M 3:00:00 "$CAP" -- task "$KIT" ;;
  progress)
    NAME=${2:?name}; JN=${3:?watched job name}; J=${4:?job id}; T=${5:?task}
    submit "$NAME" - 1 1000M 0:40:00 1 --dependency=after:${J}_$T -- \
      progress "$R/logs/${JN}_${J}_$T.out" 1 ;;
  *) echo "mode must be probe, array or progress" >&2; exit 2 ;;
esac
