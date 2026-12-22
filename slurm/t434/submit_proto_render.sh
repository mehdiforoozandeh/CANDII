#!/bin/bash
# t434 next/proto_render submitter (laptop): rendering-side prototypes on the final train-only
# models, no training. One sbatch per call. Every call first passes
# `python -m tools.t434.budget gate --add <cap>` (cap = tasks x CPUs x time limit), refuses a job
# name already in the ledger, and appends one row to
# cruxvault/results/t434/next/proto_render/JOBS.tsv.
#
#   submit_proto_render.sh push
#       rsync tools/t434/proto_render.py, tools/t434/shrink_train.py and
#       slurm/t434/proto_render_job.sh to $R/code (three files; the rest of the code is the
#       pilot kit $KIT, read-only here)
#   submit_proto_render.sh job <name> <array|-> <cpus> <mem> <h:mm:ss> <extra sbatch or ""> <command...>
#       <command...> runs on Fir; $R, $KIT and $CODE are expanded there.
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir`, then rerun.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
R=/scratch/mforooz/t434/proto/render
KIT=/scratch/mforooz/t434/next/single/kit
LEDGER=$REPO/cruxvault/results/t434/next/proto_render/JOBS.tsv
# the bad-node list of submit_single.sh
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30603,fc30567,fc30607,fc30556,fc30557,fc30213
SB="--parsable --account=def-maxwl --gres=none --exclude=$EXCL --open-mode=append"

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
worst() {  # tasks x CPUs x time limit, rounded up
  awk -v arr="$1" -v c="$2" -v t="$3" 'BEGIN{
    n = 0; s = arr; sub(/%.*/, "", s)
    if (s == "-") n = 1
    else { m = split(s, parts, ","); for (i = 1; i <= m; i++) {
      if (parts[i] ~ /-/) { split(parts[i], q, "-"); n += q[2] - q[1] + 1 } else n += 1 } }
    split(t, p, ":"); h = p[1] + p[2] / 60 + p[3] / 3600
    x = n * c * h; printf "%d", (x == int(x)) ? x : int(x) + 1 }'
}
case "${1:?mode push|job}" in
  push)
    remote "mkdir -p $R/code $R/logs"
    cd "$REPO"
    rsync -a -e 'ssh -o BatchMode=yes' tools/t434/proto_render.py tools/t434/shrink_train.py \
      slurm/t434/proto_render_job.sh "$H:$R/code/"
    remote "cd $R/code && md5sum *" ;;
  job)
    shift
    name=$1 arr=$2 cpus=$3 mem=$4 tl=$5 extra=$6; shift 6
    [[ "$name" == t434_pr_* ]] || { echo "job names start with t434_pr_: $name" >&2; exit 2; }
    [ ! -f "$LEDGER" ] || [ -z "$(awk -F'\t' -v k="$name" 'NR>1 && $1==k' "$LEDGER")" ] \
      || { echo "refused: $name is already in $LEDGER" >&2; exit 1; }
    [ "${mem%M}" -le $((cpus * 4000)) ] || { echo "$name: mem $mem above 4000M x $cpus" >&2; exit 2; }
    cap=$(worst "$arr" "$cpus" "$tl")
    (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$cap") >&2 \
      || { echo "budget gate refused $name (+$cap CPU-h)" >&2; exit 1; }
    a=""; [ "$arr" = - ] || a="--array=$arr"
    j=$(remote "mkdir -p $R/logs && cd $R && R=$R KIT=$KIT CODE=$R/code && sbatch $SB --export=ALL --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl $extra --output=$R/logs/%x_%A.out $*" | tail -1)
    j=${j%%;*}
    [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
    [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
    printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$j" "$([ "$arr" = - ] || echo "$arr")" "$cpus" "$tl" "$cap" \
      "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
    echo "$name: $j (cap $cap CPU-h)" ;;
  *) echo "mode must be push or job" >&2; exit 2 ;;
esac
