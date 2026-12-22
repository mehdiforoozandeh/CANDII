#!/bin/bash
# t434 next/proto_height submitter (laptop). One sbatch per call. Every call first passes
# `python -m tools.t434.budget gate --add <cap>` (cap = tasks x CPUs x time limit), refuses a job
# name already in the ledger, and appends one row to
# cruxvault/results/t434/next/proto_height/JOBS.tsv. Job names start with t434_ph_.
#   submit_proto_height.sh push
#       rsync the diagnosis code to $R/code (the rest is the pilot kit, read-only)
#   submit_proto_height.sh kit
#       build $R/kit: links to the pilot kit, with src, tools/minicandi, tools/t434 and slurm copied from the pilot kit and KIT_FILES
#       from this branch (training arms need changed code; a full copy would add 7,000 files)
#   submit_proto_height.sh job <name> <array|-> <cpus> <mem> <h:mm:ss> <dep names or ""> <command...>
#       <command...> runs on Fir with $R, $KIT, $JOB set (JOB = the job script).
#   submit_proto_height.sh train <name> <config name> <seed> <h:mm:ss>
#       slurm/minicandi/train.sh from $R/kit, 12 CPUs, run dir $R/runs/<config name>/seed<seed>
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir`, then rerun.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
R=/scratch/mforooz/t434/proto/height
KIT=$R/kit
BASEKIT=/scratch/mforooz/t434/next/single/kit
TABLES=/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34
LEDGER=$REPO/cruxvault/results/t434/next/proto_height/JOBS.tsv
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30603,fc30567,fc30607,fc30556,fc30557,fc30213,fc30219
SB="--parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL"

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
jobid() { [ -f "$LEDGER" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' "$LEDGER" | tail -1 || true; }
worst() {  # tasks x CPUs x time limit, rounded up
  awk -v arr="$1" -v c="$2" -v t="$3" 'BEGIN{
    n = 0; s = arr; sub(/%.*/, "", s)
    if (s == "-") n = 1
    else { m = split(s, parts, ","); for (i = 1; i <= m; i++) {
      if (parts[i] ~ /-/) { split(parts[i], q, "-"); n += q[2] - q[1] + 1 } else n += 1 } }
    split(t, p, ":"); h = p[1] + p[2] / 60 + p[3] / 3600
    x = n * c * h; printf "%d", (x == int(x)) ? x : int(x) + 1 }'
}
deps() {  # deps <afterok|afterany> <name,name,...>: only jobs that are still live are chained
  local kind=$1 ids=() n id st
  for n in ${2//,/ }; do
    id=$(jobid "$n"); [ -n "$id" ] || { echo "dependency $n is not in the ledger" >&2; exit 2; }
    st=$(remote "squeue -h -j $id -o %T" | sort -u | tr '\n' ' ' || true)
    case " $st" in *PENDING*|*RUNNING*|*CONFIGURING*|*REQUEUED*|*COMPLETING*) ids+=("$id") ;; esac
  done
  [ ${#ids[@]} -eq 0 ] || echo "--dependency=$kind:$(IFS=:; echo "${ids[*]}") --kill-on-invalid-dep=yes"
}
submit() {  # name array cpus mem time "<dep flags>" output -- command
  local name=$1 arr=$2 cpus=$3 mem=$4 tl=$5 dep=$6 out=$7; shift 8
  [[ "$name" == t434_ph_* ]] || { echo "job names start with t434_ph_: $name" >&2; exit 2; }
  [ -z "$(jobid "$name")" ] || { echo "refused: $name is already in $LEDGER" >&2; exit 1; }
  [ "${mem%M}" -le $((cpus * 4000)) ] || { echo "$name: mem $mem above 4000M x $cpus" >&2; exit 2; }
  local cap; cap=$(worst "$arr" "$cpus" "$tl")
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$cap") >&2 \
    || { echo "budget gate refused $name (+$cap CPU-h)" >&2; exit 1; }
  local a=""; [ "$arr" = - ] || a="--array=$arr"
  local j
  j=$(remote "mkdir -p $R/logs && cd $R && R=$R KIT=$KIT JOB=$R/code/proto_height_job.sh && sbatch $SB --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl $dep --output=$out $*" | tail -1)
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$j" "$([ "$arr" = - ] || echo "$arr")" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
  echo "$name: $j (cap $cap CPU-h)"
}

case "${1:?mode push|kit|job|train}" in
  push)
    remote "mkdir -p $R/code $R/logs"
    cd "$REPO"
    rsync -a -e 'ssh -o BatchMode=yes' tools/t434/proto_height.py tools/t434/proto_height_sweep.py slurm/t434/proto_height_job.sh "$H:$R/code/"
    remote "cp -n /scratch/mforooz/t434/proto/render/code/shrink_train.py $R/code/ && cd $R/code && md5sum *" ;;
  kit)   # the pilot kit's code everywhere, except the files of KIT_FILES (this branch's)
    remote "set -e; mkdir -p $KIT/tools; cd $KIT; for p in $BASEKIT/*; do b=\$(basename \$p); [ \$b = tools ] || [ \$b = slurm ] || [ \$b = src ] || ln -sfn \$p \$b; done; [ ! -L src ] || rm src; rsync -a --delete --exclude __pycache__ --exclude '*.egg-info' $BASEKIT/src $KIT/; for p in $BASEKIT/tools/*; do b=\$(basename \$p); [ \$b = minicandi ] || [ \$b = t434 ] || ln -sfn \$p tools/\$b; done; rsync -a --delete --exclude __pycache__ --exclude 'configs/**' $BASEKIT/tools/minicandi $BASEKIT/tools/t434 $KIT/tools/; rsync -a --delete $BASEKIT/slurm $KIT/"
    cd "$REPO"
    rsync -Rc -e 'ssh -o BatchMode=yes' ${KIT_FILES:-tools/minicandi/losses.py tools/minicandi/train.py} tools/minicandi/configs/t434/proto_height/*.json "$H:$KIT/"
    remote "cd $KIT && find . -type f | wc -l && for f in \$(find tools/minicandi tools/t434 slurm -type f ! -path '*/configs/*'); do cmp -s \$f $BASEKIT/\$f || echo DIFF \$f; done" ;;
  job)
    shift
    name=$1 arr=$2 cpus=$3 mem=$4 tl=$5 dep=$6; shift 6
    submit "$name" "$arr" "$cpus" "$mem" "$tl" "$([ -z "$dep" ] || deps afterok "$dep")" "$R/logs/%x_%A_%a.out" -- "$@" ;;
  train)
    NAME=${2:?name}; CFG=${3:?config name}; SEED=${4:?seed}; TL=${5:?time}; AFTER=${6:-}   # AFTER: a job to continue
    OUT=$R/runs/$CFG/seed$SEED
    remote "mkdir -p $OUT && test -s $KIT/tools/minicandi/configs/t434/proto_height/$CFG.json"
    submit "$NAME" - 12 48000M "$TL" "$([ -z "$AFTER" ] || deps afterany "$AFTER")" "$OUT/train_%j.out" -- \
      "$KIT/slurm/minicandi/train.sh $KIT $KIT/tools/minicandi/configs/t434/proto_height/$CFG.json $TABLES $SEED $OUT cpu" ;;
  *) echo "mode must be push, kit, job or train" >&2; exit 2 ;;
esac
