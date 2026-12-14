#!/bin/bash
# t434 C23 submitter: blind entry 1 (recipe v1 on EIC blind MOESM2 and MOESM4) with the train+val
# model base_mm_nd_trainval, seeds 0-2. Runs on the laptop from the umbrella checkout; called by
# cruxvault/results/t434/<folder>/runall.sh, which decides when each mode is due.
#
#   bash slurm/t434/submit_blind.sh <folder> [mode]        folder: blind1 (under R)
#
# Modes (Nibi unless noted). Every mode marked [blind] first runs the order check
# (<folder>/order.py check: both looks registered, recipe v1 sha256, registration commit on
# origin/exp/t434-final-recipe and older than every blind row of <folder>/JOBS.tsv) and needs the
# gate stamp of each look on Nibi; a refusal exits 2 before any ssh.
#   plan     (default) the order verdict, the blockers, and every command below; submits nothing
#   order    the order check alone
#   ridge    Fir: fusion_job.sh STEPS=ridge, 51 tasks (training rows only; no look, no gate)
#   gate     [order] `prereg gate` for both looks (writes gate_open_utc into LOOKS.tsv); then commit
#            and push LOOKS.tsv on the umbrella branch, then `stamp`
#   stamp    [order] `core stamp` of both looks (the git check, origin reachable) -> Nibi $GATE_DIR
#   probe    [blind] core of seed 0, target 0 (C05M17), every chromosome, 24 h, via submit_core.sh
#   cores    [blind] submit_core.sh seed 0 tasks 1-50, then seeds 1,2 tasks 0-50 (THROTTLE 4 per
#            seed: at most 12 torch imports at once); then `scontrol update ExcNodeList` (slow nodes)
#   mean     [blind] core_job.sh mean --rule arithmetic, afterany on every core array
#   blend    [blind] fusion_job.sh STEPS=blend LOOK=blind1_moesm2 on a store view holding only
#            ens_arithmetic of the blindavg run, named base_mm_nd_trainval (the recipe's run)
#   entry    [blind] <folder>/blind_job.sh entry: recipe materialize moesm2 (recorded) and moesm4
#            (corrected), then the frozen scorer on each board, 51 tasks
#   collect  [blind] <folder>/blind_job.sh collect: score_ext collect --board blind,
#            fair_protocol relabel-moesm4, tools/t399/board_stats.py
# After a blind submission: `prereg update --job-ids <every blind id> --status submitted` for both
# looks (commit LOOKS.tsv and JOBS.tsv after it).
#
# Every sbatch: a name already in <folder>/JOBS.tsv is refused; `tools.t434.budget gate --add <cap>`
# first, cap = tasks x CPUs x time limit; --account=def-maxwl --gres=none --export=ALL; <= 4000 MB
# per CPU; the 21 slow Nibi nodes of Max's sprint 27 handoff are excluded (EXCL_NIBI).
# Environment: DRY_RUN=1 = plan for the given mode (no gate, no ssh, no ledger row);
# ALLOW_BLIND_STATS=1 lets the cores run while submit_core.sh cannot pass --stats-tables (blind
# <folder>/DECISIONS.md 4); NO_FETCH=1 (tests) uses the local origin ref.
# ssh exit 69 or 255: the tunnel is down; run `hpc up <cluster>`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
USAGE="usage: submit_blind.sh <folder> [plan|order|ridge|gate|stamp|probe|cores|mean|blend|entry|collect]"
[ $# -ge 1 ] && [ $# -le 2 ] || { echo "$USAGE" >&2; exit 2; }
FOLDER=$1; MODE=${2:-plan}
die() { echo "submit_blind: $*" >&2; exit 2; }
[[ "$FOLDER" =~ ^[A-Za-z0-9._-]+$ ]] || die "bad folder '$FOLDER'"
D=$REPO/cruxvault/results/t434/$FOLDER
LEDGER=$D/JOBS.tsv
[ -s "$D/targets.tsv" ] || die "$D/targets.tsv is missing"
[ -f "$D/order.py" ] || die "$D/order.py is missing"
NT=$(($(wc -l < "$D/targets.tsv") - 1))
LOOKS=(blind1_moesm2 blind1_moesm4)
LOOK=${LOOKS[0]}                     # the look the jobs name; both looks list every blind job

O=/project/def-maxwl/mforooz/ONION
KITID=${KITID:-T434C23}
KIT=/project/def-maxwl/mforooz/onion_kit/$KITID
RUN=base_mm_nd_trainval_blindavg     # run dir copies whose checkpoint reads the blind Average
RECIPE_RUN=base_mm_nd_trainval       # recipe_v1.json trainval_run
STORE=/scratch/mforooz/t434/cores
W=/scratch/mforooz/t434/$FOLDER      # = submit_core.sh WORK
VIEW=$W/store_view
FUSED=$W/cores_late
ENTRY=$W/entry
GATE_DIR=/scratch/mforooz/t434/gate
TABLES_BLIND=/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M
EVALSET=/scratch/mforooz/t399/blind/eval_tv_cap50M/evalset_blind.json
FREEZE=/scratch/mforooz/t399/blind/eval_tv_cap50M/FREEZE.md
STATS_TABLES=$O/tables/eic_v1_3
EXCL_NIBI=c321,c156,m4,c626,c630,c633,c666,c635,c649,c632,c644,c645,c685,c503,c506,c507,c508,c509,c516,c525,m3
EXCL_FIR=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
FETCH=(); [ -n "${NO_FETCH:-}" ] && FETCH=(--no-fetch)
export PYTHONPATH="$REPO/src:$REPO"

plan() { [ -f "$D/plan.tsv" ] && awk -F'\t' -v k="$1" '$1==k{print $2}' "$D/plan.tsv" || true; }
param() { local v; v=$(plan "$1"); echo "${v:-$2}"; }
jobid() { [ -f "$LEDGER" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' "$LEDGER" | tail -1 || true; }
record() {  # cluster name job_id array cpus time cap
  [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$2" "$1" "$3" "$4" "$5" "$6" "$7" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
}
remote() {  # cluster command
  local rc=0
  ssh -o BatchMode=yes "$1" "$2" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $1 exited $rc: the tunnel is down. Run 'hpc up $1', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
worst() {  # tasks x CPUs x time limit, rounded up (array "a-b%n", "k" or "-")
  awk -v arr="$1" -v c="$2" -v t="$3" 'BEGIN{
    n = 1; s = arr; sub(/%.*/, "", s)
    if (s ~ /-/) { split(s, q, "-"); n = q[2] - q[1] + 1 }
    k = split(t, p, ":"); h = (k == 3) ? p[1] + p[2] / 60 + p[3] / 3600 : p[1] / 60 + p[2] / 3600
    x = n * c * h; printf "%d", (x == int(x)) ? x : int(x) + 1 }'
}
submit() {  # cluster name array cpus mem time "env" script [extra sbatch args] -- job args
  local h=$1 name=$2 arr=$3 cpus=$4 mem=$5 tl=$6 envs=$7 script=$8; shift 8
  local extra=()
  while [ $# -gt 0 ] && [ "$1" != -- ]; do extra+=("$1"); shift; done
  shift
  [ -z "$(jobid "$name")" ] || die "refused: $name is already in $LEDGER"
  local mb=${mem%M}
  [[ "$mb" =~ ^[0-9]+$ ]] && [ "$mb" -le $((cpus * 4000)) ] || die "$name: MEM $mem > 4000M x $cpus CPUs"
  local cap; cap=$(worst "$arr" "$cpus" "$tl")
  local a="" out="$W/logs/%x_%j.out" ex=$EXCL_NIBI
  [ "$h" = fir ] && ex=$EXCL_FIR
  [ "$arr" != - ] && { a="--array=$arr"; out="$W/logs/%x_%A_%a.out"; }
  local cmd="mkdir -p $W/logs && $envs sbatch --parsable --account=def-maxwl --gres=none --export=ALL \
--exclude=$ex --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl ${extra[*]:-} \
--output=$out $script $*"
  if [ -n "${DRY_RUN:-}" ]; then echo "  would: budget gate --add $cap; ssh $h $cmd"; return 0; fi
  (cd "$REPO" && "$PY" -m tools.t434.budget gate --add "$cap") >&2 \
    || die "budget gate refused $name (+$cap CPU-h); nothing more submitted"
  local j; j=$(remote "$h" "$cmd"); j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || die "sbatch gave no job id for $name: $j"
  record "$h" "$name" "$j" "$arr" "$cpus" "$tl" "$cap"
  echo "$name $j"
}
order_check() {
  (cd "$REPO" && "$PY" "$D/order.py" check --ledger "$LEDGER" ${FETCH[@]+"${FETCH[@]}"})
}
guard() {   # the order check: refuse (exit 2, before any ssh); under DRY_RUN only report
  if order_check >&2; then return 0; fi
  [ -n "${DRY_RUN:-}" ] || die "order check refused; nothing submitted (mode $MODE)"
  echo "  (the order check refuses now; the lines below run only after it passes)"
}
blind_guard() {   # every blind mode: order check, then the stamps on Nibi
  guard
  [ -n "${DRY_RUN:-}" ] && return 0
  for l in "${LOOKS[@]}"; do
    remote nibi "test -s $GATE_DIR/$l.json" || die "no gate stamp nibi:$GATE_DIR/$l.json; run mode stamp"
  done
}
looks_update() {  # every blind job id of the ledger -> both looks, status submitted
  [ -n "${DRY_RUN:-}" ] && { echo "  would: prereg update --look <each> --job-ids <every blind id> --status submitted"; return 0; }
  local ids
  ids=$(cd "$REPO" && "$PY" "$D/order.py" ids --ledger "$LEDGER")
  [ -n "$ids" ] || return 0
  for l in "${LOOKS[@]}"; do
    (cd "$REPO" && "$PY" -m tools.t434.prereg ${FETCH[@]+"${FETCH[@]}"} update --look "$l" \
      --job-ids "$ids" --status submitted) >/dev/null
  done
  echo "LOOKS.tsv: both looks list $(echo "$ids" | tr ',' '\n' | wc -l | tr -d ' ') blind jobs; commit LOOKS.tsv and $LEDGER" >&2
}
stats_blocker() {
  if ! grep -q STATS_TABLES "$REPO/slurm/t434/submit_core.sh" "$REPO/slurm/t434/core_job.sh" 2>/dev/null; then
    echo "BLOCKER: submit_core.sh/core_job.sh pass no --stats-tables, so the class-typical C' of a blind core would come from the training rows of $TABLES_BLIND (2,394 rows), not of $STATS_TABLES (2,328, the validation board's); set ALLOW_BLIND_STATS=1 to accept"
  fi
}
core_args() {  # environment of submit_core.sh for a blind call
  echo "KIT=$KITID STORE=$STORE TABLES=$TABLES_BLIND EVALSET=$EVALSET FREEZE=$FREEZE LOOK=$LOOK STATS_TABLES=$STATS_TABLES"
}
run_core() {  # seeds tasks suffix cap_per_seed time cpus mem (calls submit_core.sh)
  local seeds=$1 tasks=$2 sfx=$3 cap=$4 tl=$5 cpus=$6 mem=$7 b
  b=$(stats_blocker)
  if [ -n "$b" ] && [ -z "${ALLOW_BLIND_STATS:-}" ]; then
    [ -n "${DRY_RUN:-}" ] && echo "  $b" || die "$b"
  fi
  local envs=(KIT="$KITID" STORE="$STORE" TABLES="$TABLES_BLIND" EVALSET="$EVALSET" FREEZE="$FREEZE"
              LOOK="$LOOK" STATS_TABLES="$STATS_TABLES" TASKS="$tasks" THROTTLE=4 CPUS="$cpus"
              MEM="$mem" TIME="$tl" CAP_PER_SEED="$cap" NO_MEAN=1 NO_PROGRESS=1
              ${sfx:+NAME_SUFFIX=$sfx})
  if [ -n "${DRY_RUN:-}" ]; then
    echo "  would: ${envs[*]} bash slurm/t434/submit_core.sh $RUN $seeds blind all nibi $FOLDER"
    echo "  would: ssh nibi scontrol update JobId=<each new array> ExcNodeList=$EXCL_NIBI"
    return 0
  fi
  local out
  out=$(env "${envs[@]}" bash "$REPO/slurm/t434/submit_core.sh" "$RUN" "$seeds" blind all nibi "$FOLDER")
  echo "$out"
  # submit_core.sh has no --exclude: exclude the slow nodes from the tasks still pending
  echo "$out" | awk '{print $2}' | while read -r j; do
    [[ "$j" =~ ^[0-9]+$ ]] && remote nibi "scontrol update JobId=$j ExcNodeList=$EXCL_NIBI" \
      || echo "WARNING: scontrol update of $j failed; its tasks may land on a slow node" >&2
  done
}
CJ=$KIT/slurm/t434/core_job.sh
FJ=$KIT/slurm/t434/fusion_job.sh
BJ=$KIT/cruxvault/results/t434/$FOLDER/blind_job.sh

do_mode() {
  case "$1" in
    order) order_check ;;
    ridge)   # training rows only: no look, no gate (fork8 DECISIONS 14)
      local rt; rt=$(param ridge_time 1:15:00)
      [ -n "${DRY_RUN:-}" ] || { remote fir "mkdir -p $W" >/dev/null
        rsync -a -e 'ssh -o BatchMode=yes' "$D/targets.tsv" "fir:$W/targets.tsv"; }
      submit fir t434_b1_ridge "0-$((NT - 1))%12" 6 24000M "$rt" "STEPS=ridge KIT=$KIT FUSED=$FUSED" "$FJ" \
        -- "$STORE" "$RECIPE_RUN" blind all "$W/targets.tsv" ;;
    gate)
      guard
      for l in "${LOOKS[@]}"; do
        if [ -n "${DRY_RUN:-}" ]; then echo "  would: python -m tools.t434.prereg gate --look $l"; continue; fi
        (cd "$REPO" && "$PY" -m tools.t434.prereg ${FETCH[@]+"${FETCH[@]}"} gate --look "$l")
      done
      echo "now: git commit -m 'C23 blind1: gates open' -- cruxvault/results/t434/prereg/LOOKS.tsv && git push origin HEAD:exp/t434-final-recipe; then mode stamp" ;;
    stamp)
      guard
      for l in "${LOOKS[@]}"; do
        if [ -n "${DRY_RUN:-}" ]; then echo "  would: python -m tools.t434.core stamp --look $l --out $D/stamps/$l.json; rsync -> nibi:$GATE_DIR/"; continue; fi
        (cd "$REPO" && "$PY" -m tools.t434.core stamp --look "$l" --out "$D/stamps/$l.json" ${FETCH[@]+"${FETCH[@]}"}) >/dev/null \
          || die "core stamp refused look $l (gate row not on origin?)"
        remote nibi "mkdir -p $GATE_DIR" >/dev/null
        rsync -a -e 'ssh -o BatchMode=yes' "$D/stamps/$l.json" "nibi:$GATE_DIR/$l.json"
      done ;;
    probe)
      blind_guard
      run_core 0 0 probe "$(worst 0 2 24:00:00)" 24:00:00 2 8000M
      looks_update ;;
    cores)
      blind_guard
      local cc cm ct tb; cc=$(param core_cpus 2); cm=$(param core_mem 8000M); ct=$(param core_time "")
      if [ -z "$ct" ]; then
        [ -n "${DRY_RUN:-}" ] || die "plan.tsv has no core_time (the probe sets it; runall.sh)"
        ct=6:00:00; echo "  (core_time from the probe; 6:00:00 shown)"
      fi
      tb="1-$((NT - 1))"
      run_core 0 "$tb" "" "$(worst "$tb" "$cc" "$ct")" "$ct" "$cc" "$cm"
      run_core 1,2 "0-$((NT - 1))" "" "$(worst "0-$((NT - 1))" "$cc" "$ct")" "$ct" "$cc" "$cm"
      looks_update ;;
    mean)
      blind_guard
      local dep; dep=$(awk -F'\t' 'NR>1 && $1 ~ /^t434_core_/{printf "%s%s", s, $3; s=":"}' "$LEDGER" 2>/dev/null || true)
      if [ -z "$dep" ]; then [ -n "${DRY_RUN:-}" ] || die "no core array in $LEDGER"; dep="<core arrays>"; fi
      submit nibi t434_b1_mean - 2 8000M "$(param mean_time 4:00:00)" "" "$CJ" --dependency=afterany:$dep -- \
        mean "$KIT" "$STORE" "$RUN" 0,1,2 blind arithmetic
      looks_update ;;
    blend)
      blind_guard
      [ -n "${DRY_RUN:-}" ] || remote nibi "mkdir -p $VIEW/$RECIPE_RUN && ln -sfn $STORE/$RUN/ens_arithmetic $VIEW/$RECIPE_RUN/ens_arithmetic" >/dev/null
      submit nibi t434_b1_blend "0-$((NT - 1))%12" 2 8000M "$(param blend_time 1:00:00)" \
        "STEPS=blend LOOK=$LOOK KIT=$KIT O=$O FUSED=$FUSED" "$FJ" -- "$VIEW" "$RECIPE_RUN" blind all "$W/targets.tsv"
      looks_update ;;
    entry)
      blind_guard
      [ -n "${DRY_RUN:-}" ] || rsync -a -e 'ssh -o BatchMode=yes' "$D/targets.tsv" "nibi:$W/targets.tsv"
      submit nibi t434_b1_entry "0-$((NT - 1))%12" 4 16000M "$(param entry_time 1:30:00)" "LOOK=$LOOK" "$BJ" -- \
        entry "$KIT" "$ENTRY" "$FUSED" "$VIEW"
      looks_update ;;
    collect)
      blind_guard
      submit nibi t434_b1_collect - 2 8000M 1:00:00 "LOOK=$LOOK" "$BJ" -- collect "$KIT" "$ENTRY"
      looks_update ;;
    *) die "$USAGE" ;;
  esac
}

if [ "$MODE" = plan ] || [ -n "${DRY_RUN:-}" ]; then
  DRY_RUN=1
  echo "== submit_blind $FOLDER: plan (nothing is submitted, gated or recorded)"
  b=$(stats_blocker); [ -n "$b" ] && echo "-- $b"
  ms=(order ridge gate stamp probe cores mean blend entry collect)
  [ "$MODE" != plan ] && ms=("$MODE")
  for m in "${ms[@]}"; do
    echo "-- mode $m:"
    if [ "$m" = order ]; then
      if order_check; then echo "  order: passed"; else echo "  order: REFUSED"; fi
      continue
    fi
    do_mode "$m" 2>&1 | grep -v '^REFUSED\|^ok ' || true
  done
  exit 0
fi
do_mode "$MODE"
