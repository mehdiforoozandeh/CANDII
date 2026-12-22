#!/bin/bash
# t434 HOLIDAY (2026-12-23, D301): full-scale trainings of the model variants and their scoring on
# the validation board and on board (4), all queued on Fir before the clusters close. Laptop side.
#
#   submit_holiday.sh kit                      build the code kit $H/kit from this branch (git files)
#   submit_holiday.sh smoke <variant>...       one health smoke job per variant (holiday_smoke.sh),
#                                              plus the two-config view smoke (nd_views.py smoke)
#   submit_holiday.sh smokedown                the scoring steps behind the cores, whole genome, on
#                                              two finished cores of the final model
#   submit_holiday.sh full "<variant>:<seeds csv> ..."   the whole chain of each variant, in the
#                                              order given (priority order). A variant needs
#                                              $H/smoke/<variant>/SMOKE_OK, or a smoke job still
#                                              queued, on which its trainings then wait afterok
#   DRY_RUN=1 ...                              print the sbatch lines and the CPU-h total only
#
# Layout on Fir (H = /scratch/mforooz/t434/holiday; nothing is written outside it):
#   runs/<variant>_{trainonly,trainval}/seed<k>   training (ends with DONE)
#   cores/<variant>_trainonly/{seed<k>,ens_arithmetic}/val   genome-wide cores, 45 validation tracks
#   board/<variant>/{fused,view,entry/<source>_<alone|blend>,BOARDS.tsv}   validation board
#   icc/pred_store/<variant>_trainonly/seed<k>     board (4) store, removed when its scores exist
#   runs/<variant>_trainonly/seed<k>/p256_sv/scores.json   board (4) result (board icc.p256.v1_7)
# Chain of one model (names t434_h_*; every dependency is set at submission):
#   tr_<V>_{to,tv}_s<k>, _r1, _r2     train.sh, 24 h / 24 h / 12 h; r1 afternotok the first, r2
#       afternotok r1 (train.py resumes exactly from ckpt.pt + train_state.pt; with DONE it exits 0)
#   core_<V>_s<k>, _p2                finalboard_job.sh core, 45 tasks; afterany the three trainings
#       (the body refuses a run with no DONE); the second pass adds only missing chromosomes
#   icc_<V>_s<k>_p<i>, _p<i>b         predict.sh shard i of 8, 12 h, and a second pass, 6 h
#   icc_<V>_s<k>_metrics, _metrics_p2 score.sh metrics phase; p2 afternotok
#       Board (4) runs in 3 lanes: a model's shards also wait for the metrics of the model before it
#       in its lane, so at most 3 stores (1,705 files each) exist at once (Fir scratch file quota).
#   icc_<V>_s<k>_clean  holiday_clean.sh afterany both metrics jobs: the store is removed when scored, else
#       packed into one tar. The next model of the lane waits for this job.
# File count: every job group appends to ONE log file; a scored rendering is removed; a collected
# entry is packed into one tar; the blended cores are removed once every entry of a variant is collected.
# Chain of one variant, behind the second core pass of every seed:
#   mean_<V>, _p2    core_job.sh mean over the seeds   blend_<V>   fusion_job.sh STEPS=blend, every
#   source (each seed, the mean), the FINAL ridge (read only)    entries_<V>   finalboard_job.sh
#   entries: recipe v2, model alone and blend, per source    collect_<V>   finalboard_job.sh collects
#   blend again as blend_<V>_c2 only if the collect failed (afternotok); entries and collect again
#   as *_c2 afterany (a collected entry is skipped)
# The ridge (final/board/cores_late/_ridge), the class-average control and the board (4) baselines
# are read in place, never refitted or written. No job needs the network: every pip call is
# --no-index. train.sh's self-resubmission is switched off (ONION_RETRY_OF), because a resubmitted
# copy would train beside the chained resume job.
# Ledgers: cruxvault/results/t434/holiday/JOBS.tsv (the budget tool's columns) and CHAIN.tsv
# (name, job_id, depends_on, purpose). A name in JOBS.tsv is never submitted twice. `full` first
# sums the CPU-h caps of everything it would submit and passes the budget gate once with the sum.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
HOST=fir
H=/scratch/mforooz/t434/holiday
KIT=$H/kit
OLDKIT=/scratch/mforooz/t434/final/kit_T434F2
F=/scratch/mforooz/t434/final
R2=/scratch/mforooz/t434_rebuild_v2
TABLES=$R2/tables/eic_v1_7_acc34of34
T17SHA=00b1d61e53d75f2a874d32907cffdfdcc5cdf0aa5e318157d265b10d2a4f7f60
EV=$R2/eval/eic_v1_7_acc34of34/evalset.json
EV_SHA=f2b197f2008284b0c2777db17a1bbe3e360f4dc147ff8c2f5e1a2cf97d2db282
AVERAGE=$R2/aux/eic_v1_7_acc34of34_average.h5
AVGCTL=$F/avg_control_v17.h5
RIDGE=$F/board/cores_late/_ridge/base_mm_nd_trainonly/val
T=$F/board/targets.tsv
BASELINES=$F/icc/baselines
TT=$F/runs/mm_tracks_eic_v1_7_acc34of34_nd.tsv
BASE_RUN=/project/def-maxwl/mforooz/ONION/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0
CFG=$KIT/tools/minicandi/configs/t434/holiday
RR=base_mm_nd_trainonly
D=$REPO/cruxvault/results/t434/holiday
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
die() { echo "submit_holiday: $*" >&2; exit 2; }
remote() {
  local rc=0
  ssh -o BatchMode=yes "$HOST" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then echo "ssh $HOST exited $rc: run 'hpc up $HOST', then rerun" >&2; exit 69; fi
  return "$rc"
}
jid() { [ -f "$L" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' "$L" | tail -1 || true; }
gate() { (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$1") >&2 || die "BUDGET GATE REFUSED +$1 CPU-h; nothing submitted"; }
# q <name> <tasks> <cpus> <h:mm:ss> <mem> <array|-> <dependency|-> <logs> <env|-> <purpose> <command>
# prints the job id. A dependency that starts with afterok or afternotok gets kill-on-invalid-dep.
q() {
  local name=$1 n=$2 cpus=$3 tl=$4 mem=$5 arr=$6 dep=$7 logs=$8 envs=$9 why=${10} cmd=${11}
  [[ "$name" == t434_h_* ]] || die "job names start with t434_h_: $name"
  local have; have=$(jid "$name")
  if [ -n "$have" ]; then echo "$have"; echo "$name: recorded $have, skip" >&2; return 0; fi
  [ "${mem%M}" -le $((cpus * 4000)) ] || die "$name: $mem above 4000M x $cpus CPUs"
  local cap; cap=$(awk -v n="$n" -v c="$cpus" -v t="$tl" 'BEGIN{split(t,p,":"); x=n*c*(p[1]+p[2]/60); printf "%d", (x==int(x))?x:int(x)+1}')
  local a="" out="$logs" dp="" e=""   # <logs> is ONE file, appended to by every job and task named with it
  [ "$arr" = - ] || a="--array=$arr"
  if [ "$dep" != - ]; then
    dp="--dependency=$dep"
    case "$dep" in *afterok*|*afternotok*) dp="$dp --kill-on-invalid-dep=yes" ;; esac
  fi
  [ "$envs" = - ] || e="export $envs && "
  local line="mkdir -p $(dirname "$logs") && ${e}$SB --open-mode=append --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl $dp --output=$out $cmd"
  if [ "$DRY" = 1 ]; then echo "DRY_$name"; echo "DRY +$cap: $line" >&2; return 0; fi
  [ "$GATED" = 1 ] || gate "$cap"
  local id; id=$(ssh -o BatchMode=yes "$HOST" "$line" </dev/null 2>/dev/null | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "sbatch gave no id for $name: '$id'"
  [ -f "$L" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$L"
  [ -f "$CH" ] || printf 'name\tjob_id\tdepends_on\tpurpose\n' > "$CH"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "${arr/#-/}" "$cpus" "$tl" "$cap" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$L"
  printf '%s\t%s\t%s\t%s\n' "$name" "$id" "${dep/#-/}" "$why" >> "$CH"
  echo "$name: $id (+$cap)" >&2; echo "$id"
}

kit() {
  mkdir -p "$D"
  remote "mkdir -p $KIT $H/logs $H/smoke && test -d $OLDKIT/src" || die "cannot make $KIT or $OLDKIT is missing"
  cd "$REPO"
  git ls-files src tools slurm configs requirements-fir.txt requirements-pypi.txt pyproject.toml \
      cruxvault/results/t434/recipe cruxvault/results/t434/arms/fork4/ARM.tsv \
      cruxvault/results/t434/arms/fork7/ARM.tsv cruxvault/results/t434/arms/fork8/ARM.tsv \
      cruxvault/results/t434/prereg cruxvault/results/t409/ontology.tsv \
      cruxvault/results/t406/blindtruth > "$D/kit_files.txt"
  [ -z "$(git status --porcelain -- src tools slurm configs)" ] || die "uncommitted changes under src, tools, slurm or configs: commit first"
  rsync -a --files-from="$D/kit_files.txt" -e 'ssh -o BatchMode=yes' "$REPO/" "$HOST:$KIT/"
  remote "cd $KIT && ln -sfn /project/def-maxwl/mforooz/onion_kit/wheels wheels && test -e wheels/ && echo 'kit=T434HOLIDAY git=$(git rev-parse --short HEAD) pushed=$(date -u +%Y-%m-%dT%H:%M:%SZ) branch=exp/t434-holiday' > .kit_stamp && cat .kit_stamp && find . | wc -l && sha256sum cruxvault/results/t434/recipe/recipe_v2.json $EV | cut -c1-64"
}

smoke() {
  local V
  for V in "$@"; do
    remote "test -s $CFG/${V}_trainonly.json && test -s $CFG/${V}_trainval.json" || die "no config of $V in the kit"
    # SMOKE_TAG=2 SMOKE_CPUS=6 SMOKE_TIME=0:45:00: a small copy that backfill can start (the first
    # copies, 12 CPUs and 3 h, did not start at our fair share); the views smoke is not repeated
    local c=${SMOKE_CPUS:-12}
    q t434_h_smoke${SMOKE_TAG:-}_$V 1 $c ${SMOKE_TIME:-3:00:00} $((c * 4000))M - - "$H/logs/smoke_$V.out" - "health smoke of $V: train, resume, cores, blend, render, one board-4 request" \
      "$KIT/slurm/t434/holiday_smoke.sh variant $KIT $V $H/smoke $TABLES $EV $T $AVGCTL $RECIPE_SHA $RIDGE" >/dev/null
    [ -z "${SMOKE_TAG:-}" ] || continue
    q t434_h_smokeviews_$V 1 2 1:00:00 8000M - - "$H/logs/smokeviews_$V.out" - "view-rule smoke of the two configs of $V (31 and 34 converted DNase-seq rows, tables hash)" \
      "$KIT/slurm/onion_kit/run.sh $KIT tools/t434/nd_views.py smoke --kit $KIT --tables $TABLES --to-config $CFG/${V}_trainonly.json --tv-config $CFG/${V}_trainval.json --base-run $BASE_RUN --track-table $TT --out $H/smoke/views_$V --want-to 31 --want-tv 34 --expect-tables-sha256 $T17SHA" >/dev/null
  done
}

smokedown() {
  q t434_h_smokedown${SMOKE_TAG:-} 1 5 ${SMOKE_TIME:-3:00:00} 20000M - - "$H/logs/smokedown.out" - "scoring steps behind the cores, whole genome, two finished cores of the final model" \
    "$KIT/slurm/t434/holiday_smoke.sh down $KIT $H/smoke $F/cores/final_mm_nd_trainonly/seed0 $TABLES $T $AVGCTL $RECIPE_SHA $RIDGE" >/dev/null
}

lane_get() { [ -f "$LANES" ] && awk -F'\t' -v k="$1" '$1==k{v=$2} END{print v}' "$LANES" || true; }
lane_set() { [ "$DRY" = 1 ] || printf '%s\t%s\n' "$1" "$2" >> "$LANES"; }

model() {  # model <variant> <seed> <lane>: trainings, cores, board (4). Prints nothing; sets C2 (second core pass id)
  local V=$1 k=$2 lane=$3 role long a b c OUT trio_to="" trio_tv=""
  for role in to tv; do
    case $role in to) long=trainonly ;; tv) long=trainval ;; esac
    OUT=$H/runs/${V}_$long/seed$k
    [ "$DRY" = 1 ] || remote "mkdir -p $OUT"
    local cmd="$KIT/slurm/minicandi/train.sh $KIT $CFG/${V}_$long.json $TABLES $k $OUT cpu"
    a=$(q t434_h_tr_${V}_${role}_s$k 1 12 24:00:00 48000M - "${SMOKEDEP:--}" "$OUT/train.out" "ONION_RETRY_OF=holiday" "train $V $long seed $k" "$cmd")
    b=$(q t434_h_tr_${V}_${role}_s${k}_r1 1 12 24:00:00 48000M - "afternotok:$a${SMOKEDEP:+,$SMOKEDEP}" "$OUT/train.out" "ONION_RETRY_OF=holiday" "resume 1 of $V $long seed $k, only if the first job failed" "$cmd")
    c=$(q t434_h_tr_${V}_${role}_s${k}_r2 1 12 12:00:00 48000M - "afternotok:$b${SMOKEDEP:+,$SMOKEDEP}" "$OUT/train.out" "ONION_RETRY_OF=holiday" "resume 2 of $V $long seed $k, only if resume 1 failed" "$cmd")
    case $role in to) trio_to="$a:$b:$c" ;; tv) trio_tv="$a:$b:$c" ;; esac
  done
  TV_TRIOS="$TV_TRIOS ${V}:s$k:$trio_tv"
  local RUN=$H/runs/${V}_trainonly/seed$k c1
  c1=$(q t434_h_core_${V}_s$k $NT 3 6:00:00 12000M "0-$((NT - 1))%8" "afterany:$trio_to" "$H/logs/core_${V}_s$k.out" - "validation cores of $V seed $k, 45 tracks, whole genome" \
    "$KIT/slurm/t434/finalboard_job.sh core $KIT $RUN $T $H/cores $TABLES $EV")
  C2=$(q t434_h_core_${V}_s${k}_p2 $NT 3 4:00:00 12000M "0-$((NT - 1))%8" "afterany:$c1" "$H/logs/core_${V}_s$k.out" - "second pass of the cores of $V seed $k (adds only missing chromosomes)" \
    "$KIT/slurm/t434/finalboard_job.sh core $KIT $RUN $T $H/cores $TABLES $EV")
  # board (4)
  local PS=$H/icc/pred_store/${V}_trainonly/seed$k prev i p p2 all="" dp m m2
  prev=$(lane_get "$lane")
  dp="afterany:$trio_to${prev:+:$prev}"
  for i in 0 1 2 3 4 5 6 7; do
    p=$(q t434_h_icc_${V}_s${k}_p$i 1 8 12:00:00 32000M - "$dp" "$H/logs/icc_${V}_s$k.out" "ONION_SHARD=$i/8 ONION_REQUIRE_DONE=1" "board 4 predictions of $V seed $k, shard $i of 8" \
      "$KIT/slurm/onion_eval/predict.sh $KIT $RUN $EV $PS")
    p2=$(q t434_h_icc_${V}_s${k}_p${i}b 1 8 6:00:00 32000M - "afterany:$p" "$H/logs/icc_${V}_s$k.out" "ONION_SHARD=$i/8 ONION_REQUIRE_DONE=1" "second pass of shard $i (stores only missing requests)" \
      "$KIT/slurm/onion_eval/predict.sh $KIT $RUN $EV $PS")
    all="$all:$p:$p2"
  done
  local menv="ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$PS ONION_REFS_FROM=$BASELINES ONION_SCORE_WORKERS=16"
  local mcmd="$KIT/slurm/onion_eval/score.sh $KIT $EV $RUN/p256_sv run $RUN"
  m=$(q t434_h_icc_${V}_s${k}_metrics 1 20 4:00:00 80000M - "afterany${all}" "$H/logs/icc_${V}_s$k.out" "$menv" "board 4 scores of $V seed $k -> runs/${V}_trainonly/seed$k/p256_sv/scores.json; removes the store" "$mcmd")
  m2=$(q t434_h_icc_${V}_s${k}_metrics_p2 1 20 8:00:00 80000M - "afternotok:$m" "$H/logs/icc_${V}_s$k.out" "$menv" "second pass of the board 4 scores, only if the first failed" "$mcmd")
  local cl
  cl=$(q t434_h_icc_${V}_s${k}_clean 1 1 3:00:00 4000M - "afterany:$m:$m2" "$H/logs/icc_${V}_s$k.out" - "removes the board 4 store of $V seed $k when scored, else packs it into one tar" \
    "$KIT/slurm/t434/holiday_clean.sh $PS $RUN/p256_sv")
  lane_set "$lane" "$cl"
}

variant() {  # variant <variant> <seeds csv>
  local V=$1 seeds=$2 k tails="" srcs="" B=$H/board/$1 RN=${1}_trainonly
  for k in ${seeds//,/ }; do
    model "$V" "$k" "$((NMODEL % 3))"; NMODEL=$((NMODEL + 1))
    tails="$tails:$C2"; srcs="$srcs,seed$k"
  done
  srcs="${srcs#,},ens_arithmetic"
  if [ "$DRY" != 1 ]; then   # store views of each source, and the final ridge under the name the blend looks up
    remote "mkdir -p $B/fused/_ridge/$RN && ln -sfn $RIDGE $B/fused/_ridge/$RN/val && for s in ${srcs//,/ }; do mkdir -p $B/view/\${s}_alone/$RR $B/view/\${s}_blend/$RR && ln -sfn $H/cores/$RN/\$s $B/view/\${s}_alone/$RR/ens_arithmetic && ln -sfn $B/fused/$RN/\$s $B/view/\${s}_blend/$RR/ens_arithmetic && mkdir -p $B/score_cache $B/entry/\${s}_alone $B/entry/\${s}_blend && ln -sfn $B/score_cache $B/entry/\${s}_alone/score_cache && ln -sfn $B/score_cache $B/entry/\${s}_blend/score_cache; done"
  fi
  local nsrc; nsrc=$(echo "$srcs" | tr ',' '\n' | wc -l | tr -d ' ')
  local eh=$(( (nsrc * 2 * 6 + 59) / 60 + 1 )) bh=$(( (nsrc + 3) / 2 ))   # 4 min a rendering measured; 6 allowed, plus 1 h
  local mn mn2 bl en co arr="0-$((NT - 1))%12" LG=$H/logs/board_$V.out
  local mcmd="$KIT/slurm/t434/core_job.sh mean $KIT $H/cores $RN $seeds val arithmetic"
  mn=$(q t434_h_mean_$V 1 2 6:00:00 8000M - "afterany$tails" "$LG" - "seed mean of the cores of $V (seeds $seeds)" "$mcmd")
  mn2=$(q t434_h_mean_${V}_p2 1 2 10:00:00 8000M - "afternotok:$mn" "$LG" - "second pass of the seed mean, only if the first failed" "$mcmd")
  local fenv="STEPS=blend KIT=$KIT FUSED=$B/fused WEIGHT=$WEIGHT TABLES=$TABLES AVERAGE=$AVERAGE"
  local bcmd="$KIT/slurm/t434/fusion_job.sh $H/cores $RN val all $T"
  local ecmd="$KIT/slurm/t434/finalboard_job.sh entries $KIT $B $srcs $T $TABLES $AVGCTL $RECIPE_SHA"
  local ccmd="$KIT/slurm/t434/finalboard_job.sh collects $KIT $B $NT"
  bl=$(q t434_h_blend_$V $NT 4 $bh:00:00 16000M "$arr" "afterany:$mn:$mn2" "$LG" "$fenv" "blend of every source of $V with the final ridge, model share $WEIGHT, mean-matched" "$bcmd")
  en=$(q t434_h_entries_$V $NT 5 $eh:00:00 20000M "$arr" "afterany:$bl" "$LG" "ENTRY_KEEP_RAW=0" "validation board of $V: recipe v2, model alone and blend, each seed and the seed mean" "$ecmd")
  co=$(q t434_h_collect_$V 1 2 1:00:00 8000M - "afterany:$en" "$LG" "COLLECT_PACK=1" "board files of $V -> board/$V/BOARDS.tsv" "$ccmd")
  bl=$(q t434_h_blend_${V}_c2 $NT 4 $bh:00:00 16000M "$arr" "afternotok:$co" "$LG" "$fenv" "second chain, only if the collect failed: blend (finished work is skipped)" "$bcmd")
  en=$(q t434_h_entries_${V}_c2 $NT 5 $eh:00:00 20000M "$arr" "afterany:$bl" "$LG" "ENTRY_KEEP_RAW=0" "second chain: entries (a scored track is skipped)" "$ecmd")
  q t434_h_collect_${V}_c2 1 2 1:00:00 8000M - "afterany:$en" "$LG" "COLLECT_PACK=1" "second chain: board files of $V" "$ccmd" >/dev/null
}

# smokedep <variant>: "" when $H/smoke/<variant>/SMOKE_OK exists; "afterok:<id>" while the variant's
# smoke job is still pending or running (every training of the variant then waits for it, and SLURM
# cancels them all if the smoke fails: a variant with a failed smoke never trains); else it stops.
# SMOKE_JOB_<variant>=<name> names a resubmitted smoke job.
smokedep() {
  local V=$1 id st nm
  [ "$DRY" = 1 ] && return 0
  remote "test -s $CFG/${V}_trainonly.json && test -s $CFG/${V}_trainval.json" || die "$V: no config in the kit"
  if remote "test -e $H/smoke/$V/SMOKE_OK"; then return 0; fi
  nm=SMOKE_JOB_$V; nm=${!nm:-t434_h_smoke_$V}
  id=$(jid "$nm"); [ -n "$id" ] || die "$V: no SMOKE_OK and no smoke job $nm in the ledger; not queued"
  st=$(remote "squeue -h -j $id -o %T" | head -1)
  case "$st" in PENDING|RUNNING|CONFIGURING) echo "afterok:$id" ;;
    *) die "$V: no SMOKE_OK and its smoke job $id is '$st' (failed or gone); not queued" ;; esac
}

full() {
  local spec V seeds
  NMODEL=$( [ -f "$LANES" ] && wc -l < "$LANES" | tr -d ' ' || echo 0 ); TV_TRIOS=""
  # GATE_ON_SMOKE=1: every variant is checked before anything is submitted and its trainings wait
  # on its smoke. Default off (2026-12-23, coordinator ruling, DECISIONS.md H18): no smoke could
  # start before access closed, and a spurious smoke failure would cancel a variant for two weeks.
  [ "${GATE_ON_SMOKE:-0}" != 1 ] || for spec in $1; do smokedep "${spec%%:*}" >/dev/null; done
  if [ "$DRY" != 1 ]; then
    local got; got=$(remote "sha256sum $EV $KIT/cruxvault/results/t434/recipe/recipe_v2.json" | awk '$1 ~ /^[0-9a-f]+$/ && length($1) == 64 {print $1}' | tr '\n' ' ')
    [ "$got" = "$EV_SHA $RECIPE_SHA " ] || die "eval set or the kit's recipe has another sha256: $got"
    remote "test -s $AVGCTL && test -d $RIDGE/pred/full/counts && test -d $BASELINES && test -s $T && test -s $TT" || die "a shared input is missing on Fir"
    local tot; tot=$(DRY_RUN=1 bash "${BASH_SOURCE[0]}" full "$1" 2>&1 >/dev/null | awk '/^DRY \+/{x = $2; sub(/^\+/, "", x); sub(/:$/, "", x); t += x} END{print t + 0}')
    [[ "$tot" =~ ^[0-9]+$ ]] || die "the dry run gave no total"
    echo "gate: +$tot CPU-h for '$1'" >&2
    gate "$tot"; GATED=1
  fi
  for spec in $1; do SMOKEDEP=$([ "${GATE_ON_SMOKE:-0}" != 1 ] || smokedep "${spec%%:*}"); variant "${spec%%:*}" "${spec#*:}"; done
  echo "TRAINVAL$TV_TRIOS"
}

case "${1:-}" in
  kit) kit ;;
  smoke) shift; smoke "$@" ;;
  smokedown) smokedown ;;
  full) full "${2:?\"<variant>:<seeds> ...\"}" ;;
  *) die "usage: submit_holiday.sh kit | smoke <variant>... | smokedown | full \"<variant>:<seeds> ...\"" ;;
esac
