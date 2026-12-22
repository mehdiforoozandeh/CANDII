#!/bin/bash
# t434 next/single submitter (laptop). One sbatch per call; every call first passes
# `python -m tools.t434.budget gate --add <cap>` (cap = tasks x CPUs x time limit), refuses a job
# name already in the ledger, and appends one row to cruxvault/results/t434/next/single/JOBS.tsv.
#
#   submit_single.sh kit                     rsync the changed files over the scratch kit
#   submit_single.sh train <name> <config name> <seed> <time> [dep job name]
#       slurm/minicandi/train.sh, 12 CPUs, run dir $R/runs/<config name>/seed<seed>
#   submit_single.sh core <name> <run> <seed> <variant|raw> <targets file> <chroms> <array> <time> [dep job name]
#       single_job.sh core, 2 CPUs per task. <variant> is a folder of <run dir>/avg; the model is
#       read through the link $R/runs/<run>.<variant>/seed<seed>, made here.
#   submit_single.sh fork <name> <base seed> <time> [dep job name]
#       single_job.sh fork: three branches of sg_base seed <base seed> (config sg_fork_b<seed>),
#       then their weight average -> $R/runs/sg_fork.soup/seed<base seed>
#   submit_single.sh corerun <name> <run dir> <targets file> <chroms> <array> <time> [dep job name] [lab]
#   submit_single.sh score <name> <store> <sources file> <targets file> <tables> <avg control> \
#                    <out dir> <chroms> <array> <time> [dep job names, comma separated: afterany] [cap|notagcap] [anchor root]
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir`, then rerun.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
R=${SG_ROOT:-/scratch/mforooz/t434/next/single}   # SG_* : overrides of slurm/t434/submit_proto.sh
KIT=$R/kit
R2=/scratch/mforooz/t434_rebuild_v2
TABLES=$R2/tables/eic_v1_7_acc34of34
EV=$R2/eval/eic_v1_7_acc34of34/evalset.json
TC=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/score_cache/validation
LEDGER=${SG_LEDGER:-$REPO/cruxvault/results/t434/next/single/JOBS.tsv}
PREFIX=${SG_PREFIX:-t434_sg_}
CFGDIR=${SG_CFGDIR:-next_single}
# the bad-node list of submit_final.sh plus the five slow nodes of the tuning lead (leads/hpo)
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30603,fc30567,fc30607,fc30556,fc30557,fc30213,fc20605,fc20616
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
  [[ "$name" == "$PREFIX"* ]] || { echo "job names start with $PREFIX: $name" >&2; exit 2; }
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

MODE=${1:?mode kit|train|core|score}
case "$MODE" in
  kit)
    remote "test -d $KIT/tools/t434" || { echo "$KIT is missing: copy /scratch/mforooz/t434/final/kit_T434F2 first" >&2; exit 2; }
    cd "$REPO"
    rsync -aR -e 'ssh -o BatchMode=yes' tools/minicandi/weight_average.py tools/minicandi/train.py \
      tools/t434/single.py slurm/t434/single_job.sh tools/minicandi/configs/t434/$CFGDIR \
      ${SG_KIT_FILES:-} "$H:$KIT/"
    remote "cd $KIT && md5sum tools/minicandi/weight_average.py tools/minicandi/train.py tools/t434/single.py slurm/t434/single_job.sh" ;;
  train)
    NAME=${2:?name}; CFG=${3:?config name}; SEED=${4:?seed}; TL=${5:?time}; DEP=${6:-}
    OUT=$R/runs/$CFG/seed$SEED
    remote "mkdir -p $OUT && test -s $KIT/tools/minicandi/configs/t434/$CFGDIR/$CFG.json"
    submit "$NAME" - 12 48000M "$TL" "$([ -z "$DEP" ] || deps ${DEPKIND:-afterok} "$DEP")" "$OUT/train_%j.out" -- \
      "$KIT/slurm/minicandi/train.sh $KIT $KIT/tools/minicandi/configs/t434/$CFGDIR/$CFG.json $TABLES $SEED $OUT cpu" ;;
  core)
    NAME=${2:?name}; RUN=${3:?run}; SEED=${4:?seed}; VAR=${5:?variant|raw}; TG=${6:?targets}
    CHROMS=${7:?chroms}; ARR=${8:?array}; TL=${9:?time}; DEP=${10:-}
    RD=$R/runs/$RUN/seed$SEED
    if [ "$VAR" != raw ]; then
      remote "mkdir -p $R/runs/$RUN.$VAR && ln -sfn $R/runs/$RUN/seed$SEED/avg/$VAR $R/runs/$RUN.$VAR/seed$SEED"
      RD=$R/runs/$RUN.$VAR/seed$SEED
    fi
    STORE=$R/cores; [ "$CHROMS" = chr1,chr8,chr21 ] || STORE=$R/cores_${CHROMS//,/_}
    submit "$NAME" "$ARR" 2 8000M "$TL" "$([ -z "$DEP" ] || deps afterok "$DEP")" "$R/logs/%x_%A_%a.out" -- \
      "$KIT/slurm/t434/single_job.sh core $KIT $RD $TG $STORE $TABLES $EV $CHROMS" ;;
  score)
    NAME=${2:?name}; STORE=${3:?store}; SRC=${4:?sources}; TG=${5:?targets}; TB=${6:?tables}
    AVGCTL=${7:?avg control}; OUT=${8:?out}; CHROMS=${9:?chroms}; ARR=${10:?array}; TL=${11:?time}
    DEP=${12:-}; FLAG=${13:-cap}; ANCHOR=${14:-}
    submit "$NAME" "$ARR" 3 12000M "$TL" "$([ -z "$DEP" ] || deps afterany "$DEP")" "$R/logs/%x_%A_%a.out" -- \
      "$KIT/slurm/t434/single_job.sh score $KIT $STORE $SRC $TG $TB $TC $AVGCTL $OUT $CHROMS $FLAG $ANCHOR" ;;
  fork)
    NAME=${2:?name}; B=${3:?base seed}; TL=${4:?time}; DEP=${5:-}
    CFG=$KIT/tools/minicandi/configs/t434/next_single/sg_fork_b$B.json
    remote "mkdir -p $R/runs/sg_fork_b$B && test -s $CFG"
    submit "$NAME" - 12 48000M "$TL" "$([ -z "$DEP" ] || deps afterok "$DEP")" "$R/logs/%x_%j.out" -- \
      "$KIT/slurm/t434/single_job.sh fork $KIT $CFG $TABLES $R/runs/sg_fork_b$B 10,11,12 $R/runs/sg_fork.soup/seed$B" ;;
  corerun)   # core on an explicit run dir <...>/<run>/seed<k> (no variant link)
    NAME=${2:?name}; RD=${3:?run dir}; TG=${4:?targets}; CHROMS=${5:?chroms}; ARR=${6:?array}
    TL=${7:?time}; DEP=${8:-}; LAB=${9:-typical}
    STORE=${SG_STORE:-$R/cores}; [ -n "${SG_STORE:-}" ] || [ "$CHROMS" = chr1,chr8,chr21 ] || STORE=$R/cores_${CHROMS//,/_}
    submit "$NAME" "$ARR" 2 8000M "$TL" "$([ -z "$DEP" ] || deps ${DEPKIND:-afterok} "$DEP")" "$R/logs/%x_%A_%a.out" -- \
      "$KIT/slurm/t434/single_job.sh core $KIT $RD $TG $STORE $TABLES $EV $CHROMS $LAB" ;;
  *) echo "mode must be kit, train, core, corerun, fork or score" >&2; exit 2 ;;
esac
