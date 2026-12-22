#!/bin/bash
# t434 next/proto_lik submitter (laptop): fast prototypes of the likelihood and calibration ideas.
# One sbatch per call; every call first passes `python -m tools.t434.budget gate --add <cap>`
# (cap = tasks x CPUs x time limit), refuses a job name already in the ledger, and appends one row
# to cruxvault/results/t434/next/proto_lik/JOBS.tsv. Job names start with t434_pl_.
#
#   submit_proto_lik.sh kit                   rsync the branch's tools, src and slurm over the kit
#   submit_proto_lik.sh train <name> <config name> <seed> <time> [dep job name]
#       slurm/minicandi/train.sh, 12 CPUs, run dir $R/runs/<config name>/seed<seed>
#   submit_proto_lik.sh dump <name> <run dir> <out npz> <time> [dep job name]
#       proto_lik_job.sh dump: the scorer's own arrays of the proxy targets, 8 CPUs
#   submit_proto_lik.sh dumpstore <name> <run dir> <evalset> <prediction store> <out npz> <time>
#       proto_lik_job.sh dump --pred-store: the same arrays from a board scoring's stored forwards
#   submit_proto_lik.sh eval <name> <time> <cpus> <args of tools.t434.proto_lik, quoted>
#       proto_lik_job.sh eval: any `python -m tools.t434.proto_lik <args>` (no model)
#   submit_proto_lik.sh core <name> <run dir> <targets file> <chroms> <array> <time> [dep job name]
#       single_job.sh core (tools.t434.core predict --split val), 2 CPUs per task, store $R/cores
#   submit_proto_lik.sh score <name> <sources file> <targets file> <out dir> <chroms> <array> <time> [dep names]
#       single_job.sh score (tools.t434.single score), 3 CPUs per task
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir`, then rerun.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
R=/scratch/mforooz/t434/proto/lik
KIT=$R/kit
R2=/scratch/mforooz/t434_rebuild_v2
TABLES=$R2/tables/eic_v1_7_acc34of34
EV=$R2/eval/eic_v1_7_acc34of34/evalset.json
TC=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/score_cache/validation
AVGCTL=/scratch/mforooz/t434/final/avg_control_v17.h5
LEDGER=$REPO/cruxvault/results/t434/next/proto_lik/JOBS.tsv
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
    n = 1; s = arr; sub(/%.*/, "", s)
    if (s ~ /-/ && s != "-") { split(s, q, "-"); n = q[2] - q[1] + 1 }
    k = split(t, p, ":"); h = (k == 3) ? p[1] + p[2] / 60 + p[3] / 3600 : p[1] / 60 + p[2] / 3600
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
  [[ "$name" == t434_pl_* ]] || { echo "job names start with t434_pl_: $name" >&2; exit 2; }
  [ -z "$(jobid "$name")" ] || { echo "refused: $name is already in $LEDGER" >&2; exit 1; }
  local cap; cap=$(worst "$arr" "$cpus" "$tl")
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$cap") >&2 \
    || { echo "budget gate refused $name (+$cap CPU-h)" >&2; exit 1; }
  local a=""; [ "$arr" = - ] || a="--array=$arr"
  local j
  j=$(remote "mkdir -p $R/logs && cd $R && sbatch $SB --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl $dep --output=$out $*" | tail -1)
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$j" "$([ "$arr" = - ] || echo "$arr")" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
  echo "$name: $j (cap $cap CPU-h)"
}

MODE=${1:?mode kit|train|dump|dumpstore|eval|core|score}
case "$MODE" in
  kit)
    remote "test -d $KIT/tools/t434" || { echo "$KIT is missing: copy /scratch/mforooz/t434/final/kit_T434F2 first" >&2; exit 2; }
    cd "$REPO"
    rsync -rc -e 'ssh -o BatchMode=yes' --exclude '__pycache__' tools src slurm "$H:$KIT/"
    remote "cd $KIT && md5sum tools/minicandi/mm_lik.py tools/minicandi/losses.py tools/minicandi/train.py slurm/t434/proto_lik_job.sh tools/t434/proto_lik.py 2>&1" ;;
  train)
    NAME=${2:?name}; CFG=${3:?config name}; SEED=${4:?seed}; TL=${5:?time}; DEP=${6:-}
    OUT=$R/runs/$CFG/seed$SEED
    remote "mkdir -p $OUT && test -s $KIT/tools/minicandi/configs/t434/proto_lik/$CFG.json"
    submit "$NAME" - 12 48000M "$TL" "$([ -z "$DEP" ] || deps afterok "$DEP")" "$OUT/train_%j.out" -- \
      "$KIT/slurm/minicandi/train.sh $KIT $KIT/tools/minicandi/configs/t434/proto_lik/$CFG.json $TABLES $SEED $OUT cpu" ;;
  dump)
    NAME=${2:?name}; RD=${3:?run dir}; OUT=${4:?out npz}; TL=${5:?time}; DEP=${6:-}
    submit "$NAME" - 8 32000M "$TL" "$([ -z "$DEP" ] || deps afterok "$DEP")" "$R/logs/%x_%j.out" -- \
      "$KIT/slurm/t434/proto_lik_job.sh dump $KIT $RD $R/proxy/evalset.json $OUT" ;;
  dumpstore)   # the stored forwards of a board scoring: <evalset> is the board's own eval set
    NAME=${2:?name}; RD=${3:?run dir}; EVS=${4:?evalset}; STORE=${5:?prediction store}; OUT=${6:?out npz}; TL=${7:?time}
    submit "$NAME" - 4 32000M "$TL" "" "$R/logs/%x_%j.out" -- \
      "$KIT/slurm/t434/proto_lik_job.sh dump $KIT $RD $EVS $OUT $STORE" ;;
  eval)
    NAME=${2:?name}; TL=${3:?time}; CPUS=${4:?cpus}; ARGS=${5:?args}
    submit "$NAME" - "$CPUS" "$((CPUS * 4000))M" "$TL" "" "$R/logs/%x_%j.out" -- \
      "$KIT/slurm/t434/proto_lik_job.sh eval $KIT $ARGS" ;;
  core)
    NAME=${2:?name}; RD=${3:?run dir}; TG=${4:?targets}; CHROMS=${5:?chroms}; ARR=${6:?array}
    TL=${7:?time}; DEP=${8:-}
    submit "$NAME" "$ARR" 2 8000M "$TL" "$([ -z "$DEP" ] || deps afterok "$DEP")" "$R/logs/%x_%A_%a.out" -- \
      "$KIT/slurm/t434/single_job.sh core $KIT $RD $TG $R/cores $TABLES $EV $CHROMS" ;;
  score)
    NAME=${2:?name}; SRC=${3:?sources}; TG=${4:?targets}; OUT=${5:?out}; CHROMS=${6:?chroms}
    ARR=${7:?array}; TL=${8:?time}; DEP=${9:-}
    submit "$NAME" "$ARR" 3 12000M "$TL" "$([ -z "$DEP" ] || deps afterany "$DEP")" "$R/logs/%x_%A_%a.out" -- \
      "$KIT/slurm/t434/single_job.sh score $KIT $R/cores $SRC $TG $TABLES $TC $AVGCTL $OUT $CHROMS cap" ;;
  *) echo "mode must be kit, train, dump, dumpstore, eval, core or score" >&2; exit 2 ;;
esac
