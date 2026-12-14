#!/bin/bash
# t434 C19: train the base with each library's enrichment strength (log nsc of the target,
# standardized on the training base rows) as an output-side request input
# (tools/minicandi/strength_input.py, a model_file over tools/minicandi/mm_head.py). Train-only,
# 3 seeds, Fir. Run from the repo root on the Mac; called by
# cruxvault/results/t434/arms/fork5_strength/runall.sh:
#
#   bash slurm/t434/submit_strength.sh        (DRY_RUN=1 prints the sbatch lines, submits nothing)
#
# Chain (each job name is submitted once; a name already in JOBS.tsv is never resubmitted):
#   t434_strength_smoke    strength_input.py smoke: builds the strength table
#       ($RUNS/strength_eic_v1_3.tsv) if absent, else checks it equals a fresh build; prints the
#       imputed share; checks the base config builds bit for bit; forward and backward on real
#       batches -> $RUNS/strength_smoke/smoke.json
#   t434_strength_to_s{0,1,2}   afterok the smoke; 12 CPUs, 48000M, 16 h, as the base (C7)
# A dependency is chained only while it is live; a COMPLETED one is not chained; any other state
# stops the script. Every sbatch first passes `python -m tools.t434.budget gate --add <cap>`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/T434C19
O=/project/def-maxwl/mforooz/ONION
T13=$O/tables/eic_v1_3
RUNS=$O/runs_t434
ST=$RUNS/strength_eic_v1_3.tsv
CFG=$KIT/tools/minicandi/configs/t434/strength_trainonly.json
CFG_BASE=$KIT/tools/minicandi/configs/t434/base_mm_nd_trainonly.json
AVG_TO=/scratch/mforooz/t434/aux/eic_v1_3_nd_average.h5
TT=$RUNS/mm_tracks_eic_v1_3_nd.tsv
LOGS=$RUNS/strength_logs
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
COMMON="--account=def-maxwl --parsable --exclude=$EXCL --nice=100 --gres=none --export=ALL"
JOBS=$REPO/cruxvault/results/t434/arms/fork5_strength/JOBS.tsv
PY=(env PYTHONPATH="$REPO/src" /Users/mforooz/miniforge3/envs/candii/bin/python)
DRY=${DRY_RUN:-0}

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
recorded() { [ -f "$JOBS" ] && awk -F'\t' -v n="$1" '$1==n{print $3}' "$JOBS" | tail -1; }

dep() {  # dep <name>...: prints "--dependency=afterok:a:b --kill-on-invalid-dep=yes" or ""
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

submit() {  # submit <name> <cpus> <time> <mem> <cap> <dep args> <output> <command...>
  local name=$1 cpus=$2 time=$3 mem=$4 cap=$5 deps=$6 out=$7; shift 7
  if [ -n "$(recorded "$name")" ]; then echo "$name: recorded $(recorded "$name"), skip"; return; fi
  local line="sbatch $COMMON --job-name=$name --cpus-per-task=$cpus --time=$time --mem=$mem $deps --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY $line"; return; fi
  (cd "$REPO" && "${PY[@]}" -m tools.t434.budget gate --add "$cap") || { echo "budget gate refused $name" >&2; exit 1; }
  local id
  id=$(remote "cd $RUNS && $line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || { echo "$name: sbatch gave '$id'" >&2; exit 1; }
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\tfir\t%s\t\t%s\t%s\t%s\t%s\n' "$name" "$id" "$cpus" "$time" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id"
}

remote "test -e $KIT/tools/minicandi/strength_input.py && test -e $CFG && test -e $CFG_BASE && test -e $T13/measurements.tsv && test -e $AVG_TO && test -e $TT" \
  || { echo "kit $KIT, its configs, $T13, $AVG_TO or $TT missing (push the kit first)" >&2; exit 2; }
[ "$DRY" = 1 ] || remote "mkdir -p $LOGS $RUNS/strength_smoke $RUNS/strength_trainonly/seed{0,1,2}"

submit t434_strength_smoke 2 1:00:00 8000M 2 "" "$LOGS/%x_%j.out" \
  "$KIT/slurm/onion_kit/run.sh $KIT tools/minicandi/strength_input.py smoke --kit $KIT --tables $T13 --config $CFG --base-config $CFG_BASE --table $ST --out $RUNS/strength_smoke"
SM=$(dep t434_strength_smoke)
for s in 0 1 2; do
  OUT=$RUNS/strength_trainonly/seed$s
  submit t434_strength_to_s$s 12 16:00:00 48000M 88 "$SM" "$OUT/train_%j.out" \
    "$KIT/slurm/minicandi/train.sh $KIT $CFG $T13 $s $OUT cpu"
done
