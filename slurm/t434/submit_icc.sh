#!/bin/bash
# t434 C9: ICC scores of one trained t434 run seed on the 256-region confirmation set
# (eval/eic_v1_3/evalset.json, sha256 4ece1ab3...), same-view pass, scored as t408 scored its arms
# (slurm/t408/submit.sh, stage predict): 8 predict shards into a prediction store, then the
# two-step metrics phase with the reference terms of eval/eic_v1_3/baselines.
# Run from the repo root on the Mac; called by cruxvault/results/t434/icc/runall.sh:
#
#   bash slurm/t434/submit_icc.sh <run> <seed>          8 shards + metrics (names already recorded
#                                                       are skipped, never resubmitted)
#   bash slurm/t434/submit_icc.sh <run> <seed> probe    shard 0 only (the probe)
#   DRY_RUN=1 ...                                       print the sbatch lines, submit nothing
#
# <run> is a folder of O/runs_t434 (plan I10), e.g. base_mm_nd_trainonly. Outputs on Fir:
#   store   /scratch/mforooz/onion/pred_store/runs_t434/<run>/same_view/seed<k> (kept after scoring:
#           ONION_KEEP_PRED_STORE=1; t408 removed it)
#   scores  O/runs_t434/<run>/seed<k>/p256_sv/scores.json
# Differences from t408 (R/icc/DECISIONS.md): the metrics job runs on 20 CPUs x 4000 MB with 16
# score workers (t408: 16 CPUs, 125G, i.e. above 4000 MB per core); job names start with t434_;
# a dependency is chained only while it is live. Every sbatch first passes
# `python -m tools.t434.budget gate --add <cap>`, and its row goes to R/icc/JOBS.tsv.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/T434C9
O=/project/def-maxwl/mforooz/ONION
EV13=$O/eval/eic_v1_3/evalset.json
EV_SHA=4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb
BASE=$O/eval/eic_v1_3/baselines
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
COMMON="--account=def-maxwl --parsable --exclude=$EXCL --nice=100 --gres=none --export=ALL"
JOBS=$REPO/cruxvault/results/t434/icc/JOBS.tsv
PY=(env PYTHONPATH="$REPO/src" /Users/mforooz/miniforge3/envs/candii/bin/python)
DRY=${DRY_RUN:-0}
# Caps (CPU-h) from t408's measured cost (Fir jobs 9165859-67): shards 3.27-4.30 h, mean 3.48 h,
# x 8 CPUs = 28; metrics 1.78 h x 20 CPUs = 36. Per seed 8 x 28 + 36 = 260; 3 seeds 780.
CAP_SHARD=28
CAP_METRICS=36

USAGE="usage: submit_icc.sh <run> <seed> [probe]"
RUN=${1:?$USAGE}
s=${2:?$USAGE}
MODE=${3:-all}
[[ "$RUN" =~ ^[A-Za-z0-9_]+$ ]] || { echo "bad run name $RUN" >&2; exit 2; }
[[ "$s" =~ ^[0-9]+$ ]] || { echo "bad seed $s" >&2; exit 2; }
case "$MODE" in all|probe) ;; *) echo "$USAGE" >&2; exit 2 ;; esac
OUT=$O/runs_t434/$RUN/seed$s
SUB=$OUT/p256_sv
STORE=/scratch/mforooz/onion/pred_store/runs_t434/$RUN/same_view/seed$s
TAG=t434_icc_${RUN}_s$s

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
recorded() { [ -f "$JOBS" ] && awk -F'\t' -v n="$1" '$1==n{print $3}' "$JOBS" | tail -1; }

dep() {  # dep <name>...: "--dependency=afterok:a:b --kill-on-invalid-dep=yes" over the live ones
  local ids=() n id st
  for n in "$@"; do
    id=$(recorded "$n")
    if [ -z "$id" ]; then
      [ "$DRY" = 1 ] && { ids+=("DRY_$n"); continue; }
      echo "dependency $n is not recorded" >&2; exit 2
    fi
    st=$(remote "sacct -j $id -X -n -o State" | awk 'NF==1 && $1 ~ /^[A-Z_]+$/{print $1; exit}')
    case "$st" in
      COMPLETED) ;;
      ""|PENDING|RUNNING|CONFIGURING|REQUEUED|RESIZING|SUSPENDED) ids+=("$id") ;;
      *) echo "dependency $n ($id) is $st: not chaining; fix it and record a retry" >&2; exit 2 ;;
    esac
  done
  [ ${#ids[@]} -eq 0 ] || echo "--dependency=afterok:$(IFS=:; echo "${ids[*]}") --kill-on-invalid-dep=yes"
}

submit() {  # submit <name> <cpus> <time> <mem> <cap> <env> <dep args> <output> <command...>
  local name=$1 cpus=$2 time=$3 mem=$4 cap=$5 envs=$6 deps=$7 out=$8; shift 8
  if [ -n "$(recorded "$name")" ]; then echo "$name: recorded $(recorded "$name"), skip"; return; fi
  local line="sbatch $COMMON --job-name=$name --cpus-per-task=$cpus --time=$time --mem=$mem $deps --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY budget gate --add $cap; ${envs:+export $envs; }$line"; return; fi
  (cd "$REPO" && "${PY[@]}" -m tools.t434.budget gate --add "$cap") || { echo "budget gate refused $name" >&2; exit 1; }
  local id
  # env values hold no comma (sbatch-export-comma-split); --export=ALL carries them to the job
  id=$(remote "cd $O/runs_t434 && ${envs:+export $envs && }$line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || { echo "$name: sbatch gave '$id'" >&2; exit 1; }
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\tfir\t%s\t\t%s\t%s\t%s\t%s\n' "$name" "$id" "$cpus" "$time" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id"
}

remote "test -d $KIT/tools/onion_eval && test -e $KIT/tools/minicandi/mm_head.py && test -e $OUT/DONE && test -e $OUT/ckpt.pt && test -d $BASE" \
  || { echo "kit $KIT, $OUT/DONE (training finished), $OUT/ckpt.pt or $BASE missing" >&2; exit 2; }
got=$(remote "sha256sum $EV13" | awk '{print $1}')
[ "$got" = "$EV_SHA" ] || { echo "eval set $EV13 has sha256 $got, want $EV_SHA" >&2; exit 2; }
[ "$DRY" = 1 ] || remote "mkdir -p $SUB"

SHARDS=(0 1 2 3 4 5 6 7)
[ "$MODE" = probe ] && SHARDS=(0)
for i in "${SHARDS[@]}"; do
  submit ${TAG}_p$i 8 6:00:00 32000M $CAP_SHARD "ONION_SHARD=$i/8" "" "$SUB/predict_${i}of8_%j.out" \
    "$KIT/slurm/onion_eval/predict.sh $KIT $OUT $EV13 $STORE"
done
[ "$MODE" = probe ] && exit 0
DEPS=$(dep ${TAG}_p0 ${TAG}_p1 ${TAG}_p2 ${TAG}_p3 ${TAG}_p4 ${TAG}_p5 ${TAG}_p6 ${TAG}_p7)
# The store is kept (ONION_KEEP_PRED_STORE=1): the ICC distribution arms (C14) read it. The first
# metrics names (${TAG}_metrics, 2026-12-14) were cancelled while pending because they lacked the
# flag; the name below is their replacement.
submit ${TAG}_metrics_keep 20 4:00:00 80000M $CAP_METRICS \
  "ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$STORE ONION_REFS_FROM=$BASE ONION_SCORE_WORKERS=16 ONION_KEEP_PRED_STORE=1" \
  "$DEPS" "$SUB/metrics_%j.out" "$KIT/slurm/onion_eval/score.sh $KIT $EV13 $SUB run $OUT"
