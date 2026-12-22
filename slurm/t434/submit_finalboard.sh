#!/bin/bash
# t434 FINAL: score recipe v2's final train-only models (tables eic_v1_7_acc34of34) on Fir.
# Modelled on slurm/t434/submit_valboard.sh (validation board) and slurm/t434/submit_icc.sh plus
# submit_icc_recipe.sh (imputation-correction-calibration board); only the tables, the evaluation
# set, the runs, the kit, the job names and the ledgers change. Runs on the laptop.
#
#   bash slurm/t434/submit_finalboard.sh board    the validation board, all 45 tracks
#   bash slurm/t434/submit_finalboard.sh icc      the imputation-correction-calibration board
#   bash slurm/t434/submit_finalboard.sh all      both (the default)
#   bash slurm/t434/submit_finalboard.sh status   one sacct call per ledger; submits nothing
#   bash slurm/t434/submit_finalboard.sh pull     copy finished board files and score jsons here
#   DRY_RUN=1 ...                                 print the gate requests and sbatch lines only
#
# Everything is chained at submission; no stage waits on a person. A job name already in its
# ledger is skipped, never resubmitted. NAME_SUFFIX=_r1 submits the stages again under fresh
# names after a failure: a stage whose newest job (any _r<N>) is pending, running or completed
# in every task is kept, and a dependency is the newest job recorded under the name.
# KEEP="<name> ..." never resubmits the named stages (for a stage whose valid job is an older row).
#
# VALIDATION BOARD (ledger cruxvault/results/t434/final/board/JOBS.tsv, work $W on Fir):
#   t434_fboard_ridge       fusion_job.sh STEPS=ridge, 45 tasks: the neighbour-cell ridge reads
#                           training rows only, so it does not wait for training and starts now
#   t434_fboard_core_s<k>   finalboard_job.sh core, 45 tasks, %8: the genome-wide core of seed k;
#                           afterok on training job t434_final_to_s<k> (final/JOBS.tsv)
#   t434_fboard_coremean    core_job.sh mean, arithmetic, seeds 0,1,2; afterany the three arrays
#   t434_fboard_blend       fusion_job.sh STEPS=blend at the recipe's weight; afterany mean, ridge
#   t434_fboard_avgctl      finalboard_job.sh avgctl: the class-average training control of the
#                           new tables -> $F/avg_control_v17.h5 (scratch kit kit_T434F2)
#   t434_fboard_entry       finalboard_job.sh entry: recipe materialize + the frozen scorer, 45
#                           tasks; afterany the blend, afterok the control
#   t434_fboard_collect     finalboard_job.sh collect: refuses unless all 45 are scored
# All 45 tracks are model rows: tables eic_v1_7_acc34of34 hold a target row for C34M02 and C50M02,
# which the previous board filled with the Average (PI ruling: the board is all 45).
# Dependencies. A training job is chained with afterok: a failed training cancels its core array
# (--kill-on-invalid-dep). Between the board's own arrays the dependency is afterany, as in
# submit_valboard.sh, so one lost array task does not cancel 44 finished tracks; every later
# stage fails on a missing input and the collect refuses a partial board. The train+val jobs
# (t434_final_tv_s<k>) gate nothing here: only the blind entry reads those models
# (slurm/t434/submit_finalblind.sh, not submitted until the PI registers it).
#
# IMPUTATION-CORRECTION-CALIBRATION BOARD (ledger final/icc/JOBS.tsv, work $F/icc on Fir), board
# icc.p256.v1_7 of leaderboard/boards.json:
#   t434_ficc_base_<name>   score.sh baseline depth_only_scaling | pseudoreplicate_floor: the pair
#                           reference terms of the new eval set (--refs-from needs these two)
#   t434_ficc_s<k>_p<i>     predict.sh shard i of 8, seed k; afterok training t434_final_to_s<k>
#   t434_ficc_s<k>_metrics  score.sh metrics phase on the kept store; afterok shards, baselines
#   t434_ficc_ensemble      icc_recipe_job.sh ensemble of the three seed stores (recipe step 1)
#   t434_ficc_metrics_ens3  score.sh metrics phase on the ensemble store
# Recipe v2 has icc_distribution "none", so the row of this board is the 3-seed ensemble alone
# (cruxvault/results/t434/recipe/RECIPE.md). Nothing is fitted on a scored experiment (D97).
#
# Every sbatch first passes `python -m tools.t434.budget gate --add <cap>`, cap = tasks x CPUs x
# time limit, and a refusal stops the script. --account=def-maxwl --gres=none --export=ALL, the
# bad-node exclude list, <= 4000 MB per CPU. ssh exit 69 or 255: run `hpc up fir`, then rerun.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/T434AUDITFIX   # scoring code identical to the branch (md5, 2026-12-21)
F=/scratch/mforooz/t434/final                           # everything new goes here, never /project
R2=/scratch/mforooz/t434_rebuild_v2
TABLES=$R2/tables/eic_v1_7_acc34of34
EV=$R2/eval/eic_v1_7_acc34of34/evalset.json
EV_SHA=f2b197f2008284b0c2777db17a1bbe3e360f4dc147ff8c2f5e1a2cf97d2db282   # = icc.p256.v1_7 regime_sha256
AVERAGE=$R2/aux/eic_v1_7_acc34of34_average.h5           # the ridge's training Average (rebuild gate)
AVGCTL=$F/avg_control_v17.h5                            # class-average training control (mixed control),
                                                        # rebuilt on $TABLES by t434_fboard_avgctl (D281)
KITS=$F/kit_T434F2                                      # scratch kit (T434AUDITFIX + the smoke fix): runs avgctl
RUNS=$F/runs
RUN=final_mm_nd_trainonly
JOBDIR=$F/jobs
JB=$JOBDIR/finalboard_job.sh
W=$F/board
STORE=$F/cores
VIEW=$W/store_view
FUSED=$W/cores_late
ENTRY=$W/entry_v2
ICC=$F/icc
RECIPE=$REPO/cruxvault/results/t434/recipe/recipe_v2.json
D=$REPO/cruxvault/results/t434/final
TRAIN_LEDGER=$D/JOBS.tsv
BOARD_LEDGER=$D/board/JOBS.tsv
ICC_LEDGER=$D/icc/JOBS.tsv
NT=45
SFX=${NAME_SUFFIX:-}
DRY=${DRY_RUN:-0}
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
COMMON="--parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL"
die() { echo "submit_finalboard: $*" >&2; exit 2; }

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
jobid() {  # jobid <ledger> <name>: the id of the newest row named <name> or <name>_r<N>
  [ -f "$1" ] || return 0   # rows are appended in time order, so the last match is the newest retry
  awk -F'\t' -v k="$2" 'NR>1 && ($1==k || (index($1, k"_r")==1 && substr($1, length(k)+3) ~ /^[0-9]+$/)){print $3}' "$1" | tail -1
}
worst() {  # tasks x CPUs x time limit, rounded up (array "a-b%n" or "-")
  awk -v arr="$1" -v c="$2" -v t="$3" 'BEGIN{
    n = 1; s = arr; sub(/%.*/, "", s)
    if (s ~ /,/) n = split(s, q, ",")
    else if (s ~ /-/ && s != "-") { split(s, q, "-"); n = q[2] - q[1] + 1 }
    k = split(t, p, ":"); h = (k == 3) ? p[1] + p[2] / 60 + p[3] / 3600 : p[1] / 60 + p[2] / 3600
    x = n * c * h; printf "%d", (x == int(x)) ? x : int(x) + 1 }'
}
# dep <afterok|afterany> <ledger> <name>...: the --dependency flag over the named jobs that are
# still live. A dependency is chained only while it is live (pending or running), as
# submit_base.sh's dep(): a COMPLETED one is not chained (Fir forgets a finished job after 30 s,
# and a dependency on a forgotten id is refused). Under afterok any other ended state stops the
# script; under afterany an ended job is simply not chained. An array is read task by task.
dep() {
  local kind=$1 ledger=$2; shift 2
  local ids=() n id st
  for n in "$@"; do
    id=$(jobid "$ledger" "$n")
    if [ -z "$id" ]; then
      [ "$DRY" = 1 ] && { ids+=("DRY_$n"); continue; }
      die "dependency $n is not recorded in $ledger"
    fi
    st=$(remote "sacct -j $id -X -n -P -o State" | awk '{print $1}' | sort -u | tr '\n' ' ')
    case " $st" in
      "  "|" "|*" PENDING "*|*" RUNNING "*|*" CONFIGURING "*|*" REQUEUED "*|*" RESIZING "*|*" SUSPENDED "*|*" COMPLETING "*)
        ids+=("$id") ;;
      " COMPLETED ") ;;
      *) [ "$kind" = afterany ] || die "dependency $n ($id) is '$st': not chaining; fix it, then rerun with NAME_SUFFIX" ;;
    esac
  done
  [ ${#ids[@]} -eq 0 ] && return 0
  local flag="--dependency=$kind:$(IFS=:; echo "${ids[*]}")"
  [ "$kind" = afterok ] && flag="$flag --kill-on-invalid-dep=yes"
  echo "$flag"
}
# submit <ledger> <log dir> <name> <array|-> <cpus> <mem> <time> <env> <dep flags> -- <command...>
# <env> is "K=V K=V" with no comma in a value (sbatch --export splits on commas; the values are
# exported in the remote shell and --export=ALL carries them).
submit() {
  local ledger=$1 logs=$2 base=$3 name=$3$SFX arr=$4 cpus=$5 mem=$6 tl=$7 envs=$8 deps=$9; shift 10
  local have; have=$(awk -F'\t' -v k="$name" 'NR>1 && $1==k{print $3}' "$ledger" 2>/dev/null | tail -1 || true)
  if [ -n "$have" ]; then echo "$name: recorded $have, skip"; return 0; fi
  case " ${KEEP:-} " in *" $base "*) echo "$base: in KEEP, not resubmitted"; return 0 ;; esac
  if [ -n "$SFX" ] && [ "$DRY" != 1 ] && [ "${FORCE:-0}" != 1 ]; then   # a rerun keeps an earlier job that is live or done
    local prev st
    prev=$(jobid "$ledger" "$base")
    if [ -n "$prev" ]; then
      st=$(remote "sacct -j $prev -X -n -P -o State" | awk '{print $1}' | sort -u | tr '\n' ' ')
      if [ -n "$st" ] && [ -z "$(echo "$st" | tr ' ' '\n' | grep -vE '^(PENDING|RUNNING|COMPLETED)?$')" ]; then
        echo "$base: $prev is '$st', kept"; return 0
      fi
    fi
  fi
  local mb=${mem%M}
  [[ "$mb" =~ ^[0-9]+$ ]] && [ "$mb" -le $((cpus * 4000)) ] || die "$name: mem $mem above 4000M x $cpus CPUs"
  local cap; cap=$(worst "$arr" "$cpus" "$tl")
  local a="" out="$logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$logs/%x_%A_%a.out"; }
  local line="sbatch $COMMON --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl $deps --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY gate --add $cap; ${envs:+export $envs; }$line"; return 0; fi
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$cap") >&2 \
    || die "budget gate refused $name (+$cap CPU-h); nothing more submitted"
  local id
  id=$(remote "mkdir -p $logs && ${envs:+export $envs && }$line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "sbatch gave no job id for $name: '$id'"
  mkdir -p "$(dirname "$ledger")"
  [ -f "$ledger" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$ledger"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$H" "$id" "${arr/#-/}" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$ledger"
  echo "$name: $id"
}

# The recipe is read, never edited: its sha256 goes to the entry job, its weight to the blend, and
# the fused store is named after its model_run, as recipe.core_path looks it up.
RECIPE_SHA=$(shasum -a 256 "$RECIPE" | cut -d' ' -f1)
WEIGHT=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["cross_cell"]["weight"])' "$RECIPE")
RECIPE_RUN=$("$PY" -c 'import json,sys,os; print(os.path.basename(json.load(open(sys.argv[1]))["model_run"]))' "$RECIPE")
[ -n "$WEIGHT" ] && [ -n "$RECIPE_RUN" ] || die "no weight or model_run in $RECIPE"

prepare() {  # checks, the job body and the target list; nothing is submitted here
  [ "$DRY" = 1 ] && return 0
  remote "test -d $KIT/tools/t434 && test -d $KIT/wheels && test -s $KIT/slurm/t434/fusion_job.sh && test -s $TABLES/measurements.tsv && test -s $AVERAGE && test -s $KITS/tools/t406/pconv.py" \
    || die "kit $KIT, tables $TABLES, $AVERAGE or $KITS is missing on Fir"
  local got; got=$(remote "sha256sum $EV" | awk '{print $1}')
  [ "$got" = "$EV_SHA" ] || die "eval set $EV has sha256 $got, want $EV_SHA"
  got=$(remote "sha256sum $KIT/cruxvault/results/t434/recipe/recipe_v2.json" | awk '{print $1}')
  [ "$got" = "$RECIPE_SHA" ] || die "the kit's recipe_v2.json ($got) is not the branch's ($RECIPE_SHA)"
  remote "mkdir -p $JOBDIR $W/logs $ICC/logs $STORE" >/dev/null
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t434/finalboard_job.sh" "$H:$JB"
  # targets: the validation leave-one-assay-out targets of the eval set (tools/t434/proxy.py
  # targets; standard library only, so it runs on the login node). Written once, then kept.
  remote "test -s $W/targets.tsv || (cd $KIT && PYTHONPATH=$KIT/src:$KIT python3 -m tools.t434.proxy targets --tables $TABLES --evalset $EV --out $W/targets.tsv)" >/dev/null
  mkdir -p "$D/board"
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$W/targets.tsv" "$D/board/targets.tsv"
  [ "$(($(wc -l < "$D/board/targets.tsv") - 1))" = "$NT" ] || die "$D/board/targets.tsv: want $NT targets"
}

board() {
  local L=$BOARD_LEDGER LG=$W/logs T=$W/targets.tsv arr="0-$((NT - 1))"
  local fenv="KIT=$KIT FUSED=$FUSED WEIGHT=$WEIGHT TABLES=$TABLES AVERAGE=$AVERAGE"
  # the blend reads only the arithmetic ensemble, under the run name the recipe looks up
  [ "$DRY" = 1 ] || remote "mkdir -p $VIEW/$RECIPE_RUN && ln -sfn $STORE/$RUN/ens_arithmetic $VIEW/$RECIPE_RUN/ens_arithmetic" >/dev/null
  # ridge: 6 CPUs as the previous board; 2 h, because the new tables hold more training tracks
  submit "$L" "$LG" t434_fboard_ridge "$arr%12" 6 24000M 2:00:00 "STEPS=ridge $fenv" "" -- \
    "$KIT/slurm/t434/fusion_job.sh" "$VIEW" "$RECIPE_RUN" val all "$T"
  # cores: the previous board measured 3.27 h and 5.4 GB a task on 2 CPUs (valboard/plan.tsv);
  # 3 CPUs, 12000M and 6 h leave room for the larger tables. %8 a seed: the venv is on node-local
  # disk, and the job body retries a failed start.
  local s
  for s in 0 1 2; do
    submit "$L" "$LG" t434_fboard_core_s$s "$arr%8" 3 12000M 6:00:00 "" \
      "$(dep afterok "$TRAIN_LEDGER" t434_final_to_s$s)" -- \
      "$JB" core "$KIT" "$RUNS/$RUN/seed$s" "$T" "$STORE" "$TABLES" "$EV"
  done
  submit "$L" "$LG" t434_fboard_coremean - 2 8000M 4:00:00 "" \
    "$(dep afterany "$L" t434_fboard_core_s0 t434_fboard_core_s1 t434_fboard_core_s2)" -- \
    "$KIT/slurm/t434/core_job.sh" mean "$KIT" "$STORE" "$RUN" 0,1,2 val arithmetic
  submit "$L" "$LG" t434_fboard_blend "$arr%12" 4 16000M 1:00:00 "STEPS=blend $fenv" \
    "$(dep afterany "$L" t434_fboard_coremean t434_fboard_ridge)" -- \
    "$KIT/slurm/t434/fusion_job.sh" "$VIEW" "$RECIPE_RUN" val all "$T"
  # the class-average training control of the new tables (t406 F3 avgctl: 2 CPUs, 16000M, 4 h on
  # eic_v1_3; 4 CPUs for the 4000 MB per CPU rule, 6 h for the larger tables). No dependency.
  SFX="" submit "$L" "$LG" t434_fboard_avgctl - 4 16000M 6:00:00 "" "" -- \
    "$JB" avgctl "$KITS" "$TABLES" "$T" "$AVGCTL"
  # the entry: afterany the blend AND afterok the control
  local d1 d2 de
  d1=$(dep afterany "$L" t434_fboard_blend); d2=$(dep afterok "$L" t434_fboard_avgctl)
  d1=${d1#--dependency=}; d2=${d2#--dependency=}; d2=${d2% --kill-on-invalid-dep=yes}
  de="${d1:+$d1}${d1:+${d2:+,}}${d2:+$d2}"; [ -z "$de" ] || de="--dependency=$de${d2:+ --kill-on-invalid-dep=yes}"
  submit "$L" "$LG" t434_fboard_entry "$arr%12" 5 20000M 1:00:00 "" "$de" -- \
    "$JB" entry "$KIT" "$ENTRY" "$VIEW" "$FUSED" "$T" "$TABLES" "$AVGCTL" "$RECIPE_SHA"
  submit "$L" "$LG" t434_fboard_collect - 2 8000M 0:30:00 "" \
    "$(dep afterany "$L" t434_fboard_entry)" -- "$JB" collect "$KIT" "$ENTRY" "$NT"
}

icc() {
  local L=$ICC_LEDGER LG=$ICC/logs BASE=$ICC/baselines s i b names
  # the pair reference terms of the new eval set (closeout_d3_submit.sh `baselines`: 16 CPUs,
  # 64000M, 12 h); they read no model, so they start now
  for b in depth_only_scaling pseudoreplicate_floor; do
    submit "$L" "$LG" t434_ficc_base_$b - 16 64000M 12:00:00 "" "" -- \
      "$KIT/slurm/onion_eval/score.sh" "$KIT" "$EV" "$BASE/$b/seed0" baseline "$b"
  done
  for s in 0 1 2; do
    local OUT=$RUNS/$RUN/seed$s PS=$ICC/pred_store/seed$s tr
    tr=$(dep afterok "$TRAIN_LEDGER" t434_final_to_s$s)
    names=()
    for i in 0 1 2 3 4 5 6 7; do   # submit_icc.sh: 8 shards, 8 CPUs, 32000M, 6 h
      submit "$L" "$LG" t434_ficc_s${s}_p$i - 8 32000M 6:00:00 "ONION_SHARD=$i/8" "$tr" -- \
        "$KIT/slurm/onion_eval/predict.sh" "$KIT" "$OUT" "$EV" "$PS"
      names+=("t434_ficc_s${s}_p$i")
    done
    # the store is kept (ONION_KEEP_PRED_STORE=1): the ensemble reads it
    submit "$L" "$LG" t434_ficc_s${s}_metrics - 20 80000M 4:00:00 \
      "ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$PS ONION_REFS_FROM=$BASE ONION_SCORE_WORKERS=16 ONION_KEEP_PRED_STORE=1" \
      "$(dep afterok "$L" "${names[@]}" t434_ficc_base_depth_only_scaling t434_ficc_base_pseudoreplicate_floor)" -- \
      "$KIT/slurm/onion_eval/score.sh" "$KIT" "$EV" "$OUT/p256_sv" run "$OUT"
  done
  names=()
  for s in 0 1 2; do for i in 0 1 2 3 4 5 6 7; do names+=("t434_ficc_s${s}_p$i"); done; done
  submit "$L" "$LG" t434_ficc_ensemble - 4 16000M 3:00:00 "" "$(dep afterok "$L" "${names[@]}")" -- \
    "$KIT/slurm/t434/icc_recipe_job.sh" ensemble "$KIT" "$ICC/ens3" \
    "$ICC/pred_store/seed0" "$ICC/pred_store/seed1" "$ICC/pred_store/seed2"
  submit "$L" "$LG" t434_ficc_metrics_ens3 - 24 96000M 2:30:00 \
    "ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$ICC/ens3 ONION_REFS_FROM=$BASE ONION_SCORE_WORKERS=16 ONION_KEEP_PRED_STORE=1" \
    "$(dep afterok "$L" t434_ficc_ensemble t434_ficc_base_depth_only_scaling t434_ficc_base_pseudoreplicate_floor)" -- \
    "$KIT/slurm/onion_eval/score.sh" "$KIT" "$EV" "$ICC/scores/ens3" run "$RUNS/$RUN/seed0"
}

# repair (2026-12-22, D291): prediction shards of board 4 ran 4.0 to more than 6 h for equal work
# (the forward pass took 5,100 to 10,200 s; reading the windows a steady 9,000 to 10,600 s), so 4
# shards of seeds 0 and 1 hit the 6 h limit and SLURM cancelled every job behind them. A shard
# stores each request once and skips a stored one, so a resubmitted shard does only what is left.
#   icc: the 4 timed-out shards again (12 h: the slowest ran 288 s a request and has at most 161
#        left); for each seed-2 shard, still running and near the limit, a second pass afterany
#        (it finds everything stored when the first pass finished); then metrics, ensemble and
#        ensemble metrics behind them.
#   board: a second pass of every core task that has not completed (a core skips a stored
#        chromosome), afterany each seed's array, and the mean job is moved behind the second
#        passes with scontrol.
# Run once, with NAME_SUFFIX=_r2. A job named in the ledger is never submitted twice.
repair() {
  [ "$SFX" = _r2 ] || die "repair: run with NAME_SUFFIX=_r2"
  local L=$ICC_LEDGER LG=$ICC/logs BASE=$ICC/baselines s i names all=() x
  export FORCE=1
  for x in "0 6" "1 0" "1 3" "1 7"; do
    set -- $x; s=$1; i=$2
    submit "$L" "$LG" t434_ficc_s${s}_p$i - 8 32000M 12:00:00 "ONION_SHARD=$i/8" "" -- \
      "$KIT/slurm/onion_eval/predict.sh" "$KIT" "$RUNS/$RUN/seed$s" "$EV" "$ICC/pred_store/seed$s"
  done
  for i in 0 1 2 3 4 5 6 7; do
    submit "$L" "$LG" t434_ficc_s2_p$i - 8 32000M 4:00:00 "ONION_SHARD=$i/8" \
      "$(dep afterany "$L" t434_ficc_s2_p$i)" -- \
      "$KIT/slurm/onion_eval/predict.sh" "$KIT" "$RUNS/$RUN/seed2" "$EV" "$ICC/pred_store/seed2"
  done
  for s in 0 1 2; do
    names=(); for i in 0 1 2 3 4 5 6 7; do names+=("t434_ficc_s${s}_p$i"); all+=("t434_ficc_s${s}_p$i"); done
    submit "$L" "$LG" t434_ficc_s${s}_metrics - 20 80000M 4:00:00 \
      "ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$ICC/pred_store/seed$s ONION_REFS_FROM=$BASE ONION_SCORE_WORKERS=16 ONION_KEEP_PRED_STORE=1" \
      "$(dep afterok "$L" "${names[@]}" t434_ficc_base_depth_only_scaling t434_ficc_base_pseudoreplicate_floor)" -- \
      "$KIT/slurm/onion_eval/score.sh" "$KIT" "$EV" "$RUNS/$RUN/seed$s/p256_sv" run "$RUNS/$RUN/seed$s"
  done
  submit "$L" "$LG" t434_ficc_ensemble - 4 16000M 3:00:00 "" "$(dep afterok "$L" "${all[@]}")" -- \
    "$KIT/slurm/t434/icc_recipe_job.sh" ensemble "$KIT" "$ICC/ens3" \
    "$ICC/pred_store/seed0" "$ICC/pred_store/seed1" "$ICC/pred_store/seed2"
  submit "$L" "$LG" t434_ficc_metrics_ens3 - 24 96000M 2:30:00 \
    "ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$ICC/ens3 ONION_REFS_FROM=$BASE ONION_SCORE_WORKERS=16 ONION_KEEP_PRED_STORE=1" \
    "$(dep afterok "$L" t434_ficc_ensemble t434_ficc_base_depth_only_scaling t434_ficc_base_pseudoreplicate_floor)" -- \
    "$KIT/slurm/onion_eval/score.sh" "$KIT" "$EV" "$ICC/scores/ens3" run "$RUNS/$RUN/seed0"
  # the validation board's cores
  L=$BOARD_LEDGER; LG=$W/logs
  local id left tails=() t
  for s in 0 1 2; do
    id=$(jobid "$L" t434_fboard_core_s$s)
    left=$(remote "sacct -j $id -X -n -P -o JobID,State" | awk -F'|' -v n=$NT '
      $2 == "COMPLETED" {sub(/.*_/, "", $1); done[$1] = 1}
      END {for (i = 0; i < n; i++) if (!(i in done)) printf "%s%d", (k++ ? "," : ""), i}')
    [ -n "$left" ] || { echo "core seed $s: every task completed"; continue; }
    CORE_TASKS=$(echo "$left" | tr ',' '\n' | wc -l | tr -d ' ') \
    submit "$L" "$LG" t434_fboard_core_s$s "$left%12" 3 12000M 3:00:00 "" \
      "$(dep afterany "$L" t434_fboard_core_s$s)" -- \
      "$JB" core "$KIT" "$RUNS/$RUN/seed$s" "$W/targets.tsv" "$STORE" "$TABLES" "$EV"
    t=$(jobid "$L" t434_fboard_core_s$s); [ "$t" != "$id" ] && tails+=("$t")
  done
  if [ ${#tails[@]} -gt 0 ]; then
    id=$(jobid "$L" t434_fboard_coremean)
    remote "scontrol update JobId=$id Dependency=afterany:$(IFS=:; echo "${tails[*]}") && scontrol show job $id | grep -o 'Dependency=[^ ]*'"
  fi
}

# nn (2026-12-23, D298; PI direction D297): three extra, labelled arms on the validation board.
# They read the same 45 targets and the same train-only cores as the recipe v2 entry and write
# only under $F/board_nn. They never replace the entry and nothing of the entry waits on them.
#   allcell_mean3   3-seed mean, blended with the all-cell ridge (no nearest-cell predictor)
#   allcell_seed0   seed 0 alone, the same ridge
#   shipped_seed0   seed 0 alone, the shipped ridge of the entry
# Each arm is recipe v2 unchanged (model share $WEIGHT, mean-matched, same rendering): the recipe
# reads <fused>/<model run>/ens_arithmetic, so an arm is a store view whose ens_arithmetic links
# to the cores it scores, and a fused folder whose _ridge links to the ridge it blends with.
nn() {
  local L=$BOARD_LEDGER NN=$F/board_nn LG=$F/board_nn/logs T=$W/targets.tsv arr="0-$((NT - 1))" a src rd deps d1 d2
  local RID=$NN/ridge_all SHIP=$FUSED/_ridge/$RECIPE_RUN/val
  if [ "$DRY" != 1 ]; then
    remote "mkdir -p $LG $RID $NN/view_mean3/$RECIPE_RUN $NN/view_seed0/$RECIPE_RUN \
      && ln -sfn $STORE/$RUN/ens_arithmetic $NN/view_mean3/$RECIPE_RUN/ens_arithmetic \
      && ln -sfn $STORE/$RUN/seed0 $NN/view_seed0/$RECIPE_RUN/ens_arithmetic \
      && for a in allcell_mean3 allcell_seed0; do mkdir -p $NN/fused_\$a/_ridge/$RECIPE_RUN && ln -sfn $RID $NN/fused_\$a/_ridge/$RECIPE_RUN/val; done \
      && mkdir -p $NN/fused_shipped_seed0/_ridge/$RECIPE_RUN && ln -sfn $SHIP $NN/fused_shipped_seed0/_ridge/$RECIPE_RUN/val" >/dev/null
    rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/t434/nn_ridge.py" "$H:$JOBDIR/nn_ridge.py"
  fi
  # the shipped ridge peaked at 23 GB and 1.35 h on 6 CPUs; the all-cell rule measured 1.45 times
  # the memory and 1.6 times the time on two chromosomes (next/noneighbour/RESULT.md)
  submit "$L" "$LG" t434_fboard_nn_ridge "$arr%12" 10 40000M 4:00:00 "" "" -- \
    "$JB" nnridge "$KIT" "$JOBDIR/nn_ridge.py" "$T" "$TABLES" "$AVERAGE" "$RID"
  for a in allcell_mean3 allcell_seed0 shipped_seed0; do
    case $a in *mean3) src=view_mean3; d1=$(dep afterany "$L" t434_fboard_coremean) ;;
               *) src=view_seed0; d1=$(dep afterany "$L" t434_fboard_core_s0) ;; esac
    d2=""; case $a in allcell*) d2=$(dep afterany "$L" t434_fboard_nn_ridge) ;; esac
    d1=${d1#--dependency=}; d2=${d2#--dependency=}
    deps="${d1}${d1:+${d2:+,}}${d2}"; [ -z "$deps" ] || deps="--dependency=$deps"
    submit "$L" "$LG" t434_fboard_nn_blend_$a "$arr%12" 4 16000M 1:00:00 \
      "STEPS=blend KIT=$KIT FUSED=$NN/fused_$a WEIGHT=$WEIGHT TABLES=$TABLES AVERAGE=$AVERAGE" "$deps" -- \
      "$KIT/slurm/t434/fusion_job.sh" "$NN/$src" "$RECIPE_RUN" val all "$T"
    submit "$L" "$LG" t434_fboard_nn_entry_$a "$arr%12" 5 20000M 1:00:00 "" \
      "$(dep afterany "$L" t434_fboard_nn_blend_$a)" -- \
      "$JB" entry "$KIT" "$NN/entry_$a" "$NN/$src" "$NN/fused_$a" "$T" "$TABLES" "$AVGCTL" "$RECIPE_SHA"
    submit "$L" "$LG" t434_fboard_nn_collect_$a - 2 8000M 0:30:00 "" \
      "$(dep afterany "$L" t434_fboard_nn_entry_$a)" -- "$JB" collect "$KIT" "$NN/entry_$a" "$NT"
  done
}

status() {
  local l ids
  for l in "$TRAIN_LEDGER" "$BOARD_LEDGER" "$ICC_LEDGER"; do
    [ -s "$l" ] || { echo "$(basename "$(dirname "$l")")/JOBS.tsv: no job recorded"; continue; }
    ids=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' "$l")
    echo "== $l"
    remote "sacct -j $ids -X -n -P -o JobID,JobName,State,Elapsed" | awk -F'|' '
      {id = $1; sub(/_.*/, "", id); split($3, w, " "); k = id " " $2; n[k SUBSEP w[1]]++; seen[k] = 1}
      END {for (k in seen) {line = k ":"; for (x in n) {split(x, q, SUBSEP); if (q[1] == k) line = line " " n[x] " " q[2]}; print line}}' | sort
  done
  remote "ls $ENTRY/scores/validation_C*M*.tsv 2>/dev/null | wc -l" | awk -v n=$NT '{print "validation scores on Fir: " $1 " of " n}'
}

pull() {  # small evidence only; the cores, stores and renderings stay on Fir
  mkdir -p "$D/board/board" "$D/icc/scores"
  if remote "test -s $ENTRY/board_validation.tsv"; then
    rsync -a -e 'ssh -o BatchMode=yes' "$H:$ENTRY/board_validation.tsv" "$H:$ENTRY/SUMMARY.md" "$D/board/board/"
    remote "ls $FUSED/_ridge/$RECIPE_RUN/val/rows/ 2>/dev/null | grep '^fail_' || true" > "$D/board/board/fusion_fails.txt"
    echo "pulled the validation board to $D/board/board"
  else echo "validation board: not collected yet"; fi
  local s got
  for s in 0 1 2 ens3; do
    local src=$RUNS/$RUN/seed$s/p256_sv/scores.json dst=$D/icc/scores/${RUN}_seed$s.json
    [ "$s" = ens3 ] && { src=$ICC/scores/ens3/scores.json; dst=$D/icc/scores/${RUN}_ens3.json; }
    if remote "test -s $src"; then
      rsync -a -e 'ssh -o BatchMode=yes' "$H:$src" "$dst"
      got=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["evalset_sha256"])' "$dst")
      [ "$got" = "$EV_SHA" ] || die "$dst was scored on eval set $got, want $EV_SHA"
      echo "pulled $dst"
    else echo "icc $s: no scores.json yet"; fi
  done
  cat <<EOF
Next, once every file above is here (rows are stamped by a person or the main session):
  P -m tools.t434.board_rows icc --board icc.p256.v1_7 --scores $D/icc/scores/${RUN}_seed{0,1,2}.json --method <slug> --kind model --label "<label>" --out row.json
  P -m tools.t434.board_rows icc --board icc.p256.v1_7 --scores $D/icc/scores/${RUN}_ens3.json --method <slug> --kind model --label "<label>" --out row_ens3.json
  P tools/leaderboard.py add row.json --board icc.p256.v1_7 --method <slug> --version t434 --date <YYYY-MM-DD>
  P -m tools.t434.board_rows eic --view validation --board-stats $D/board/board/board_validation.tsv --board-tsv $D/board/board/board_validation.tsv --published <MOESM6 csv> --method <slug> --out row_validation.json
EOF
}

case "${1:-all}" in
  board) prepare; board ;;
  icc) prepare; icc ;;
  all) prepare; board; icc ;;
  repair) prepare; repair ;;
  nn) prepare; nn ;;
  status) status ;;
  pull) pull ;;
  *) die "usage: submit_finalboard.sh [board|icc|all|status|pull]" ;;
esac
