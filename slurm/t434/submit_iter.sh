#!/bin/bash
# t434 ITER (2026-12-22): iterative-imputation variants of miniCANDI, queued on Fir before the
# clusters close. Laptop side. Design: cruxvault/results/t434/iter/DESIGN.md. It reuses the job
# bodies of the holiday chain (slurm/t434/submit_holiday.sh) from its OWN kit copy.
#
#   submit_iter.sh kit
#   submit_iter.sh infer "<label>:<spec>:<seeds csv>[:b4] ..."     family A: the final train-only
#        models, read only, under the fill iteration <spec> (tools/minicandi/iterative.py);
#        validation board per label; ":b4" adds board (4) for the first seed
#   submit_iter.sh train "<variant>:<seeds csv>:<K csv>[:<K csv for board 4>] ..."   family B:
#        trainings (train-only and train-plus-validation, resume trio), then for every K the
#        validation board (every seed and the seed mean, alone and blended) and board (4)
#   DRY_RUN=1 ...       print the sbatch lines and the CPU-h total only
#
# Layout on Fir (H = /scratch/mforooz/t434/iter; nothing is written outside it):
#   runs/<variant>_{trainonly,trainval}/seed<k>            trainings of family B
#   cores/<label>/<run name>/{seed<k>,ens_arithmetic}/val  cores; label = <arm> or <variant>_k<K>
#   board/<label>/{fused,view,entry/<source>_<alone|blend>,BOARDS.tsv}   validation board
#   icc/pred_store/<label>/seed<k> (removed when scored)   icc/score/<label>/seed<k>/scores.json
# Every job body runs behind slurm/t434/iter_guard.sh (file-count check). Iteration is switched on
# by the environment of the forward jobs only: MINICANDI_ITER (and MINICANDI_ITER_TABLES).
# One lane for the validation boards and one for board (4): a board waits for the collect (the
# clean) of the one before it, so the temporary files of one board exist at a time.
# Fir counts every array task against a per-user limit of about 5,000 queued tasks, so (I15) the
# cores run as 9 array tasks of 5 tracks (slurm/t434/iter_sweep.sh) and the second core pass, the
# blend and the entries each run as ONE job that loops over the 45 tracks.
# Time limits scale with the forward passes per batch, P = K + 1 (one plain pass for the predicted
# control): a 5-track core task gets 10 P hours (measured: one track at P = 2 took 1:55 to 2:49).
# Ledgers: cruxvault/results/t434/iter/JOBS.tsv (budget tool columns), CHAIN.tsv.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
HOST=fir
H=/scratch/mforooz/t434/iter
KIT=$H/kit
OLDKIT=/scratch/mforooz/t434/final/kit_T434F2
F=/scratch/mforooz/t434/final
R2=/scratch/mforooz/t434_rebuild_v2
TABLES=$R2/tables/eic_v1_7_acc34of34
EV=$R2/eval/eic_v1_7_acc34of34/evalset.json
EV_SHA=f2b197f2008284b0c2777db17a1bbe3e360f4dc147ff8c2f5e1a2cf97d2db282
AVERAGE=$R2/aux/eic_v1_7_acc34of34_average.h5
AVGCTL=$F/avg_control_v17.h5
RIDGE=$F/board/cores_late/_ridge/base_mm_nd_trainonly/val
T=$F/board/targets.tsv
BASELINES=$F/icc/baselines
CFG=$KIT/tools/minicandi/configs/t434/iter
RR=base_mm_nd_trainonly
FINAL_RN=final_mm_nd_trainonly
D=$REPO/cruxvault/results/t434/iter
L=$D/JOBS.tsv
CH=$D/CHAIN.tsv
LANES=$D/LANES.tsv
NT=45
EX=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30343,fc30308,fc30603,fc30567,fc30607,fc30556,fc30557,fc30213,fc20605,fc20616
SB="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EX"
DRY=${DRY_RUN:-0}
GATED=0
RECIPE=$REPO/cruxvault/results/t434/recipe/recipe_v2.json
RECIPE_SHA=$(shasum -a 256 "$RECIPE" | cut -d' ' -f1)
WEIGHT=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["cross_cell"]["weight"])' "$RECIPE")
die() { echo "submit_iter: $*" >&2; exit 2; }
remote() {
  local rc=0
  ssh -o BatchMode=yes "$HOST" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then echo "ssh $HOST exited $rc: access is closed or the tunnel is down" >&2; exit 69; fi
  return "$rc"
}
jid() { [ -f "$L" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' "$L" | tail -1 || true; }
gate() { (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$1") >&2 || die "BUDGET GATE REFUSED +$1 CPU-h; nothing submitted"; }
# q <name> <tasks> <cpus> <h:mm:ss> <mem> <array|-> <dependency|-> <logs> <env|-> <purpose> <job body and args>
q() {
  local name=$1 n=$2 cpus=$3 tl=$4 mem=$5 arr=$6 dep=$7 logs=$8 envs=$9 why=${10} cmd=${11}
  [[ "$name" == t434_i_* ]] || die "job names start with t434_i_: $name"
  local have; have=$(jid "$name")
  if [ -n "$have" ]; then echo "$have"; echo "$name: recorded $have, skip" >&2; return 0; fi
  [ "${mem%M}" -le $((cpus * 4000)) ] || die "$name: $mem above 4000M x $cpus CPUs"
  local cap; cap=$(awk -v n="$n" -v c="$cpus" -v t="$tl" 'BEGIN{split(t,p,":"); x=n*c*(p[1]+p[2]/60); printf "%d", (x==int(x))?x:int(x)+1}')
  local a="" dp="" e=""
  [ "$arr" = - ] || a="--array=$arr"
  if [ "$dep" != - ]; then
    dp="--dependency=$dep"
    case "$dep" in *afterok*|*afternotok*) dp="$dp --kill-on-invalid-dep=yes" ;; esac
  fi
  [ "$envs" = - ] || e="export $envs && "
  local line="mkdir -p $(dirname "$logs") && ${e}$SB --open-mode=append --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl $dp --output=$logs $KIT/slurm/t434/iter_guard.sh $cmd"
  if [ "$DRY" = 1 ]; then echo "DRY_$name"; echo "DRY +$cap: $line" >&2; return 0; fi
  [ "$GATED" = 1 ] || gate "$cap"
  # Fir refuses a submission while the cluster-wide job table is full ("Slurm job queue full",
  # MaxJobCount): retry one attempt at a time, 30 s apart, up to SUBMIT_TRIES (default 240 = 2 h).
  local id="" out try rc
  local ERRF; ERRF=$(mktemp -t submit_iter.XXXXXX)
  for ((try = 0; try < ${SUBMIT_TRIES:-240}; try++)); do
    rc=0; out=$(ssh -o BatchMode=yes "$HOST" "$line" </dev/null 2>"$ERRF") || rc=$?   # stdout only: the id
    if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then die "ssh $HOST exited $rc (tunnel down or access closed) at $name"; fi
    id=$(printf '%s\n' "$out" | tail -1 | cut -d';' -f1)
    [[ "$id" =~ ^[0-9]+$ ]] && break
    case "$out $(cat "$ERRF" 2>/dev/null)" in *"queue full"*|*"MaxJobCount"*|*"temporarily unable"*) echo "  $name: job table full, retry $((try + 1))" >&2; sleep 30 ;; *) die "sbatch gave no id for $name: '$out' $(tail -3 "$ERRF" 2>/dev/null)" ;; esac
  done
  [[ "$id" =~ ^[0-9]+$ ]] || die "sbatch gave no id for $name: '$id'"
  [ -f "$L" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$L"
  [ -f "$CH" ] || printf 'name\tjob_id\tdepends_on\tpurpose\n' > "$CH"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "${arr/#-/}" "$cpus" "$tl" "$cap" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$L"
  printf '%s\t%s\t%s\t%s\n' "$name" "$id" "${dep/#-/}" "$why" >> "$CH"
  echo "$name: $id (+$cap)" >&2; echo "$id"
}

kit() {
  mkdir -p "$D"
  remote "mkdir -p $KIT $H/logs && test -d $OLDKIT/src" || die "cannot make $KIT or $OLDKIT is missing"
  cd "$REPO"
  git ls-files src tools slurm configs requirements-fir.txt requirements-pypi.txt pyproject.toml \
      cruxvault/results/t434/recipe cruxvault/results/t434/arms/fork4/ARM.tsv \
      cruxvault/results/t434/arms/fork7/ARM.tsv cruxvault/results/t434/arms/fork8/ARM.tsv \
      cruxvault/results/t434/prereg cruxvault/results/t409/ontology.tsv \
      cruxvault/results/t406/blindtruth | grep -v -E '^tools/minicandi/configs/(recipe|t3|t40|t41|t42|ladder|arms|iteration)' \
      | grep -v -E '^tools/minicandi/configs/t434/(proto|leads|next|gaze)' > "$D/kit_files.txt"
  [ -z "$(git status --porcelain -- src tools slurm configs)" ] || die "uncommitted changes under src, tools, slurm or configs: commit first"
  rsync -a --files-from="$D/kit_files.txt" -e 'ssh -o BatchMode=yes' "$REPO/" "$HOST:$KIT/"
  remote "cd $KIT && ln -sfn /project/def-maxwl/mforooz/onion_kit/wheels wheels && test -e wheels/ && echo 'kit=T434ITER git=$(git rev-parse --short HEAD) pushed=$(date -u +%Y-%m-%dT%H:%M:%SZ) branch=exp/t434-iter' > .kit_stamp && cat .kit_stamp && find . | wc -l && sha256sum cruxvault/results/t434/recipe/recipe_v2.json $EV | cut -c1-64"
}

lane_get() { [ -f "$LANES" ] && awk -F'\t' -v k="$1" '$1==k{v=$2} END{print v}' "$LANES" || true; }
lane_set() { [ "$DRY" = 1 ] || printf '%s\t%s\n' "$1" "$2" >> "$LANES"; }

# cores <label> <run dir> <seed> <K> <iter env> <dependency|->: two passes; sets C2
cores() {
  local lab=$1 RUN=$2 k=$3 K=$4 ienv=$5 dep=$6 c1 P=$(( $4 + 1 ))
  local body="$KIT/slurm/t434/finalboard_job.sh core $KIT $RUN $T $H/cores/$lab $TABLES $EV"
  # 9 array tasks of 5 tracks each (decision I15); then ONE sweeper job over all 45 tracks
  c1=$(q t434_i_corec_${lab}_s$k 9 3 $(ts $((10 * P))):00:00 12000M "0-8%9" "$dep" "$H/logs/core_${lab}.out" "$ienv" "validation cores of $lab seed $k, 45 tracks in 9 chunks of 5, whole genome, K = $K" "$KIT/slurm/t434/iter_sweep.sh chunk:5:$NT $body")
  C2=$(q t434_i_coresw_${lab}_s$k 1 3 60:00:00 12000M - "afterany:$c1" "$H/logs/core_${lab}.out" "$ienv" "second pass of the cores of $lab seed $k: one job over the 45 tracks (adds only missing chromosomes)" "$KIT/slurm/t434/iter_sweep.sh all:$NT $body")
}

# icc <label> <run dir> <seed> <K> <iter env> <dependency ids "a:b"|"">: board (4), one lane
icc() {
  local lab=$1 RUN=$2 k=$3 K=$4 ienv=$5 after=$6 i p p2 all="" prev m m2 cl
  local PS=$H/icc/pred_store/$lab/seed$k SC=$H/icc/score/$lab/seed$k LG=$H/logs/icc_${lab}.out
  prev=$(lane_get icc)
  local ids="${after}${prev:+${after:+:}$prev}" dp=-
  [ -z "$ids" ] || dp="afterany:$ids"
  for i in 0 1 2 3 4 5 6 7; do
    p=$(q t434_i_icc_${lab}_s${k}_p$i 1 8 $(ts $((12 * K))):00:00 32000M - "$dp" "$LG" "ONION_SHARD=$i/8 ONION_REQUIRE_DONE=1 ${ienv/ctl_plain=1/ctl_plain=0}" "board 4 predictions of $lab seed $k, K = $K, shard $i of 8" \
      "$KIT/slurm/onion_eval/predict.sh $KIT $RUN $EV $PS")
    p2=$(q t434_i_icc_${lab}_s${k}_p${i}b 1 8 $(ts $((6 * K))):00:00 32000M - "afterany:$p" "$LG" "ONION_SHARD=$i/8 ONION_REQUIRE_DONE=1 ${ienv/ctl_plain=1/ctl_plain=0}" "second pass of shard $i (stores only missing requests)" \
      "$KIT/slurm/onion_eval/predict.sh $KIT $RUN $EV $PS")
    all="$all:$p:$p2"
  done
  local menv="ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$PS ONION_REFS_FROM=$BASELINES ONION_SCORE_WORKERS=16"
  local mcmd="$KIT/slurm/onion_eval/score.sh $KIT $EV $SC run $RUN"
  m=$(q t434_i_icc_${lab}_s${k}_metrics 1 20 4:00:00 80000M - "afterany${all}" "$LG" "$menv" "board 4 scores of $lab seed $k -> icc/score/$lab/seed$k/scores.json" "$mcmd")
  m2=$(q t434_i_icc_${lab}_s${k}_metrics_p2 1 20 8:00:00 80000M - "afternotok:$m" "$LG" "$menv" "second pass of the board 4 scores, only if the first failed" "$mcmd")
  cl=$(q t434_i_icc_${lab}_s${k}_clean 1 1 3:00:00 4000M - "afterany:$m:$m2" "$LG" - "removes the board 4 store of $lab seed $k when scored, else packs it into one tar" \
    "$KIT/slurm/t434/holiday_clean.sh $PS $SC")
  lane_set icc "$cl"
}

# board <label> <run name> <seeds csv> <tails ":id:id">: seed mean (2+ seeds), blend, entries, collect
board() {
  local lab=$1 RN=$2 seeds=$3 tails=$4 B=$H/board/$1 ST=$H/cores/$1 srcs="" k
  for k in ${seeds//,/ }; do srcs="$srcs,seed$k"; done
  srcs="${srcs#,}"
  local nseed; nseed=$(echo "$srcs" | tr ',' '\n' | wc -l | tr -d ' ')
  [ "$nseed" -lt 2 ] || srcs="$srcs,ens_arithmetic"
  if [ "$DRY" != 1 ]; then
    remote "mkdir -p $B/fused/_ridge/$RN && ln -sfn $RIDGE $B/fused/_ridge/$RN/val && for s in ${srcs//,/ }; do mkdir -p $B/view/\${s}_alone/$RR $B/view/\${s}_blend/$RR && ln -sfn $ST/$RN/\$s $B/view/\${s}_alone/$RR/ens_arithmetic && ln -sfn $B/fused/$RN/\$s $B/view/\${s}_blend/$RR/ens_arithmetic && mkdir -p $B/score_cache $B/entry/\${s}_alone $B/entry/\${s}_blend && ln -sfn $B/score_cache $B/entry/\${s}_alone/score_cache && ln -sfn $B/score_cache $B/entry/\${s}_blend/score_cache; done"
  fi
  local nsrc; nsrc=$(echo "$srcs" | tr ',' '\n' | wc -l | tr -d ' ')
  local eh=$(( (nsrc * 2 * 6 + 59) / 60 + 1 )) bh=$(( (nsrc + 3) / 2 ))
  local mn mn2 bl en co arr="0-$((NT - 1))%12" LG=$H/logs/board_$lab.out prev
  prev=$(lane_get board)
  local dep="afterany$tails${prev:+:$prev}"
  if [ "$nseed" -ge 2 ]; then
    local mcmd="$KIT/slurm/t434/core_job.sh mean $KIT $ST $RN $seeds val arithmetic"
    mn=$(q t434_i_mean2_$lab 1 2 6:00:00 8000M - "$dep" "$LG" - "seed mean of the cores of $lab (seeds $seeds)" "$mcmd")
    mn2=$(q t434_i_mean2_${lab}_p2 1 2 10:00:00 8000M - "afternotok:$mn" "$LG" - "second pass of the seed mean, only if the first failed" "$mcmd")
    dep="afterany:$mn:$mn2"
  fi
  local fenv="STEPS=blend KIT=$KIT FUSED=$B/fused WEIGHT=$WEIGHT TABLES=$TABLES AVERAGE=$AVERAGE"
  bl=$(q t434_i_blendsw_$lab 1 4 48:00:00 16000M - "$dep" "$LG" "$fenv" "blend of every source of $lab with the final ridge, model share $WEIGHT, mean-matched; one job over the 45 tracks" "$KIT/slurm/t434/iter_sweep.sh all:$NT $KIT/slurm/t434/fusion_job.sh $ST $RN val all $T")
  en=$(q t434_i_entriessw_$lab 1 5 60:00:00 20000M - "afterany:$bl" "$LG" "ENTRY_KEEP_RAW=0" "validation board of $lab: recipe v2, model alone and blend, every source; one job over the 45 tracks" "$KIT/slurm/t434/iter_sweep.sh all:$NT $KIT/slurm/t434/finalboard_job.sh entries $KIT $B $srcs $T $TABLES $AVGCTL $RECIPE_SHA")
  co=$(q t434_i_collect2_$lab 1 2 1:00:00 8000M - "afterany:$en" "$LG" "COLLECT_PACK=1" "board files of $lab -> board/$lab/BOARDS.tsv" "$KIT/slurm/t434/finalboard_job.sh collects $KIT $B $NT")
  lane_set board "$co"
}

infer_one() {   # <label>:<spec>:<seeds>[:b4]
  local lab spec seeds b4 k tails="" K first=""
  IFS=: read -r lab spec seeds b4 <<< "$1"
  K=$(echo "$spec" | tr ',' '\n' | awk -F= '$1=="k"{print $2}'); [[ "$K" =~ ^[0-9]+$ ]] || die "$lab: spec needs k="
  local ienv="MINICANDI_ITER=$spec,ctl_plain=1 MINICANDI_ITER_TABLES=$TABLES"
  for k in ${seeds//,/ }; do
    cores "$lab" "$F/runs/$FINAL_RN/seed$k" "$k" "$K" "$ienv" -
    tails="$tails:$C2"; [ -n "$first" ] || first=$k
  done
  board "$lab" "$FINAL_RN" "$seeds" "$tails"
  [ "$b4" != b4 ] || icc "$lab" "$F/runs/$FINAL_RN/seed$first" "$first" "$K" "$ienv" ""
}

# TSCALE (percent, default 100) scales the time limits of trainings, core chunks and board (4)
# shards: a 4x model measured 1.27 times the step time of the 1x model (laptop CPU, L = 1024)
# TRSCALE (percent, default TSCALE) scales the training limits only: a two-round supervised arm
# and a twice-as-long baseline take about twice the training time, at the usual inference time
ts() { echo $(( ($1 * ${TSCALE:-100} + 99) / 100 )); }

train_one() {   # <variant>:<seeds>:<K csv>[:<K csv for board 4>]
  local V seeds Ks K4 k role long a b c OUT K
  IFS=: read -r V seeds Ks K4 <<< "$1"; K4=${K4:-$Ks}
  [ "$DRY" = 1 ] || remote "test -s $CFG/${V}_trainonly.json && test -s $CFG/${V}_trainval.json" || die "$V: no config in the kit"
  local tn
  for k in ${seeds//,/ }; do
    for role in to tv; do
      case $role in to) long=trainonly ;; tv) long=trainval ;; esac
      OUT=$H/runs/${V}_$long/seed$k
      [ "$DRY" = 1 ] || remote "mkdir -p $OUT"
      local cmd="$KIT/slurm/minicandi/train.sh $KIT $CFG/${V}_$long.json $TABLES $k $OUT cpu"
      a=$(q t434_i_tr_${V}_${role}_s$k 1 12 $(( (24 * ${TRSCALE:-${TSCALE:-100}} + 99) / 100 )):00:00 48000M - - "$OUT/train.out" "ONION_RETRY_OF=iter" "train $V $long seed $k" "$cmd")
      b=$(q t434_i_tr_${V}_${role}_s${k}_r1 1 12 $(( (24 * ${TRSCALE:-${TSCALE:-100}} + 99) / 100 )):00:00 48000M - "afternotok:$a" "$OUT/train.out" "ONION_RETRY_OF=iter" "resume 1 of $V $long seed $k, only if the first job failed" "$cmd")
      c=$(q t434_i_tr_${V}_${role}_s${k}_r2 1 12 $(( (24 * ${TRSCALE:-${TSCALE:-100}} + 99) / 100 )):00:00 48000M - "afternotok:$b" "$OUT/train.out" "ONION_RETRY_OF=iter" "resume 2 of $V $long seed $k, only if resume 1 failed" "$cmd")
      eval "trio_${role}$k=\"$a:$b:$c\""
    done
    tn=trio_tv$k; TV_TRIOS="$TV_TRIOS ${V}:s$k:${!tn}"
  done
  for K in ${Ks//,/ }; do
    local lab=${V}_k$K tails="" ienv="MINICANDI_ITER=k=$K,ctl_plain=1"
    for k in ${seeds//,/ }; do
      tn=trio_to$k; cores "$lab" "$H/runs/${V}_trainonly/seed$k" "$k" "$K" "$ienv" "afterany:${!tn}"
      tails="$tails:$C2"
    done
    board "$lab" "${V}_trainonly" "$seeds" "$tails"
  done
  for K in ${K4//,/ }; do
    for k in ${seeds//,/ }; do
      [ "$K" = 1 ] || [ "$k" = "${seeds%%,*}" ] || continue     # K > 1 on board (4): first seed only
      tn=trio_to$k; icc "${V}_k$K" "$H/runs/${V}_trainonly/seed$k" "$k" "$K" "MINICANDI_ITER=k=$K,ctl_plain=1" "${!tn}"
    done
  done
}

run() {   # run <infer|train> "<specs>"
  local mode=$1 spec; TV_TRIOS=""
  if [ "$DRY" != 1 ]; then
    local got; got=$(remote "sha256sum $EV $KIT/cruxvault/results/t434/recipe/recipe_v2.json" | awk '$1 ~ /^[0-9a-f]+$/ && length($1) == 64 {print $1}' | tr '\n' ' ')
    [ "$got" = "$EV_SHA $RECIPE_SHA " ] || die "eval set or the kit's recipe has another sha256: $got"
    remote "test -s $AVGCTL && test -d $RIDGE/pred/full/counts && test -d $BASELINES && test -s $T && test -s $KIT/slurm/t434/iter_guard.sh" || die "a shared input is missing on Fir"
    local tot; tot=$(DRY_RUN=1 bash "${BASH_SOURCE[0]}" "$mode" "$2" 2>&1 >/dev/null | awk '/^DRY \+/{x = $2; sub(/^\+/, "", x); sub(/:$/, "", x); t += x} END{print t + 0}')
    [[ "$tot" =~ ^[0-9]+$ ]] && [ "$tot" -gt 0 ] || die "the dry run gave no total"
    local have; have=$([ -f "$L" ] && awk -F'\t' 'NR>1{t+=$7} END{print t+0}' "$L" || echo 0)
    [ $((have + tot)) -le "${ITER_CAP:-40000}" ] || die "cap: $have queued + $tot asked > ${ITER_CAP:-40000} CPU-h"
    echo "gate: +$tot CPU-h for '$2' (iter ledger so far $have)" >&2
    gate "$tot"; GATED=1
  fi
  for spec in $2; do ${mode}_one "$spec"; done
  echo "TRAINVAL$TV_TRIOS"
}

case "${1:-}" in
  kit) kit ;;
  infer|train) run "$1" "${2:?specs}" ;;
  *) die "usage: submit_iter.sh kit | infer \"<label>:<spec>:<seeds>[:b4] ...\" | train \"<variant>:<seeds>:<Ks>[:<K4s>] ...\"" ;;
esac
