#!/bin/bash
# t434 GZ2 (2026-12-22): full-scale trainings of the variants that the second gazing session
# ranked, with their scoring on the validation board and on board (4). A copy of
# slurm/t434/submit_gz2.sh (read its header for the chain of one model and one variant) with:
#   job names t434_g_*; everything under H = /scratch/mforooz/t434/gz2; its own kit $H/kit;
#   configs tools/minicandi/configs/t434/gz2; ledgers cruxvault/results/t434/gz2/{JOBS,CHAIN}.tsv;
#   no smoke jobs (nothing waits on a smoke; cruxvault/results/t434/gz2/build_check.py is the check);
#   per-variant settings (vset): a long-context model tiles its cores with a stride of half its
#   context (CORE_STRIDE), so a core costs the same bins as the baseline's;
#   board (4) in ONE lane (at most one store, 1,705 files, exists at a time);
#   a file-count guard of its own (guard: slurm/t434/quota_guard.sh, pattern t434_g_ jobs).
#
#   submit_gz2.sh kit                      build the code kit $H/kit from this branch (git files)
#   submit_gz2.sh guard                    the file-count guard job and its second-week copy
#   submit_gz2.sh full "<variant>:<seeds csv> ..."   the whole chain of each variant, in order
#   submit_gz2.sh extra "<variant> ..."    seed 2 of variants already queued, with a 3-seed board
#   DRY_RUN=1 ...                          print the sbatch lines and the CPU-h total only
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
HOST=fir
H=/scratch/mforooz/t434/gz2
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
CFG=$KIT/tools/minicandi/configs/t434/gz2
RR=base_mm_nd_trainonly
D=$REPO/cruxvault/results/t434/gz2
L=$D/JOBS.tsv
CH=$D/CHAIN.tsv
LANES=$D/LANES.tsv
NT=45
EX=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30343,fc30308,fc30603,fc30567,fc30607,fc30556,fc30557,fc30213,fc20605,fc20616
SWEEP=$KIT/slurm/t434/gz2_sweep.sh
SB="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EX"
DRY=${DRY_RUN:-0}
GATED=0
RECIPE=$REPO/cruxvault/results/t434/recipe/recipe_v2.json
RECIPE_SHA=$(shasum -a 256 "$RECIPE" | cut -d' ' -f1)
WEIGHT=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["cross_cell"]["weight"])' "$RECIPE")
die() { echo "submit_gz2: $*" >&2; exit 2; }
remote() {
  local rc=0
  ssh -o BatchMode=yes "$HOST" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then echo "ssh $HOST exited $rc: run 'hpc up $HOST', then rerun" >&2; exit 69; fi
  return "$rc"
}
jid() { [ -f "$L" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' "$L" | tail -1 || true; }
GZ2_CAP=97000   # coordinator cap on everything this submitter queues (CPU-h, sum of the ledger caps); 37000 until the PI raised the limit to 260000 on 2026-12-22
own_cap() {   # refuses when the gz2 ledger plus $1 passes GZ2_CAP
  local have; have=$([ -f "$L" ] && awk -F'\t' 'NR>1{t+=$7} END{print t+0}' "$L" || echo 0)
  [ $((have + $1)) -le "$GZ2_CAP" ] || die "gz2 cap: ledger $have + $1 > $GZ2_CAP CPU-h; nothing submitted"
}
gate() { own_cap "$1"; (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$1") >&2 || die "BUDGET GATE REFUSED +$1 CPU-h; nothing submitted"; }
# q <name> <tasks> <cpus> <h:mm:ss> <mem> <array|-> <dependency|-> <logs> <env|-> <purpose> <command>
# prints the job id. A dependency that starts with afterok or afternotok gets kill-on-invalid-dep.
q() {
  local name=$1 n=$2 cpus=$3 tl=$4 mem=$5 arr=$6 dep=$7 logs=$8 envs=$9 why=${10} cmd=${11}
  [[ "$name" == t434_g_* ]] || die "job names start with t434_g_: $name"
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
  # a name that is queued but not in the ledger (a submitter stopped after sbatch answered) is adopted
  if [ -z "${QSNAP:-}" ]; then
    QSNAP=$(mktemp); ssh -o BatchMode=yes "$HOST" "squeue -u \$USER -h -o '%F %j'" </dev/null 2>/dev/null | sort -u > "$QSNAP"
    [ -s "$QSNAP" ] || die "the queue did not answer; nothing submitted"
  fi
  local id ans try; id=$(awk -v k="$name" '$2 == k {print $1}' "$QSNAP" | head -1)
  [ -z "$id" ] || echo "$name: adopted from the queue as $id" >&2
  # one attempt at a time; while the cluster's job table is full (MaxJobCount), wait and try again
  for try in $(seq 1 240); do
    [[ "$id" =~ ^[0-9]+$ ]] && break
    ans=$(ssh -o BatchMode=yes "$HOST" "$line" </dev/null 2>&1 | tail -3)
    id=$(echo "$ans" | tail -1 | cut -d';' -f1)
    [[ "$id" =~ ^[0-9]+$ ]] && break
    id=""
    if echo "$ans" | grep -qiE "queue full|job queue|temporarily unable|try again|timed out|Resource temporarily"; then
      echo "$name: try $try: $(echo "$ans" | tail -1 | cut -c1-120); waiting 30 s" >&2; sleep 30; continue
    fi
    # another answer, or none: look for the name in the queue before any new sbatch
    sleep 10
    id=$(ssh -o BatchMode=yes "$HOST" "squeue -u \$USER -h -n $name -o %F" </dev/null 2>/dev/null | sort -u | head -1)
    [[ "$id" =~ ^[0-9]+$ ]] && { echo "$name: found in the queue as $id after a lost answer" >&2; break; }
    echo "$name: try $try: no job id: $(echo "$ans" | tail -1 | cut -c1-160)" >&2
    echo "$ans" | grep -qiE "error|invalid|denied" && [ "$try" -ge 3 ] && break
    id=""; sleep 20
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
      cruxvault/results/t406/blindtruth \
      | grep -v -e '^tools/minicandi/configs/' -e '^slurm/t434/submit_' -e '^slurm/t434/eic_' > "$D/kit_files.txt"
  git ls-files tools/minicandi/configs/t434/gz2 >> "$D/kit_files.txt"   # only our configs
  [ -z "$(git status --porcelain -- src tools slurm configs)" ] || die "uncommitted changes under src, tools, slurm or configs: commit first"
  rsync -a --files-from="$D/kit_files.txt" -e 'ssh -o BatchMode=yes' "$REPO/" "$HOST:$KIT/"
  remote "cd $KIT && ln -sfn /project/def-maxwl/mforooz/onion_kit/wheels wheels && test -e wheels/ && echo 'kit=T434GZ2 git=$(git rev-parse --short HEAD) pushed=$(date -u +%Y-%m-%dT%H:%M:%SZ) branch=exp/t434-gz2-variants' > .kit_stamp && cat .kit_stamp && find . | wc -l && sha256sum cruxvault/results/t434/recipe/recipe_v2.json $EV | cut -c1-64"
}

guard() {   # the file-count guard of slurm/t434/quota_guard.sh for the t434_g_ jobs (not for itself)
  local genv="T434_GUARD_PATTERN='^t434_g_[^g]' T434_GUARD_DIR=$H/guard" g1
  g1=$(q t434_g_guard 1 1 168:00:00 500M - - "$H/logs/guard.out" "$genv" "file-count guard: holds pending t434_g_ jobs at 975,000 files on Fir scratch, releases them below 950,000" "$KIT/slurm/t434/quota_guard.sh")
  q t434_g_guard2 1 1 168:00:00 500M - "afterany:$g1" "$H/logs/guard.out" "$genv" "second week of the file-count guard" "$KIT/slurm/t434/quota_guard.sh" >/dev/null
}

# vset <variant>: per-variant job settings. STRIDE = tiling stride of the cores in bins (half the context).
vset() {
  STRIDE=512
  case "$1" in
    longctx2048*) STRIDE=1024 ;;
    longctx*) STRIDE=2048 ;;
  esac
}

lane_get() { [ -f "$LANES" ] && awk -F'\t' -v k="$1" '$1==k{v=$2} END{print v}' "$LANES" || true; }
lane_set() { [ "$DRY" = 1 ] || printf '%s\t%s\n' "$1" "$2" >> "$LANES"; }

model() {  # model <variant> <seed> <lane>: trainings, cores, board (4). Prints nothing; sets C2 (second core pass id)
  local V=$1 k=$2 lane=$3 role long a b c OUT trio_to="" trio_tv=""
  vset "$V"
  for role in to tv; do
    case $role in to) long=trainonly ;; tv) long=trainval ;; esac
    OUT=$H/runs/${V}_$long/seed$k
    [ "$DRY" = 1 ] || remote "mkdir -p $OUT"
    local cmd="$KIT/slurm/minicandi/train.sh $KIT $CFG/${V}_$long.json $TABLES $k $OUT cpu"
    a=$(q t434_g_tr_${V}_${role}_s$k 1 12 24:00:00 48000M - - "$OUT/train.out" "ONION_RETRY_OF=holiday" "train $V $long seed $k" "$cmd")
    b=$(q t434_g_tr_${V}_${role}_s${k}_r1 1 12 24:00:00 48000M - "afternotok:$a" "$OUT/train.out" "ONION_RETRY_OF=holiday" "resume 1 of $V $long seed $k, only if the first job failed" "$cmd")
    c=$(q t434_g_tr_${V}_${role}_s${k}_r2 1 12 12:00:00 48000M - "afternotok:$b" "$OUT/train.out" "ONION_RETRY_OF=holiday" "resume 2 of $V $long seed $k, only if resume 1 failed" "$cmd")
    case $role in to) trio_to="$a:$b:$c" ;; tv) trio_tv="$a:$b:$c" ;; esac
  done
  TV_TRIOS="$TV_TRIOS ${V}:s$k:$trio_tv"
  local RUN=$H/runs/${V}_trainonly/seed$k c1
  c1=$(q t434_g_core_${V}_s$k $NT 3 6:00:00 12000M "0-$((NT - 1))%8" "afterany:$trio_to" "$H/logs/core_${V}_s$k.out" "CORE_STRIDE=$STRIDE" "validation cores of $V seed $k, 45 tracks, whole genome" \
    "$KIT/slurm/t434/finalboard_job.sh core $KIT $RUN $T $H/cores $TABLES $EV")
  # second pass: ONE sweeper job, the same body over the 45 ids in a loop (the cluster's job table
  # was full on 2026-12-22 and every array task needs a slot at submit time). longctx and coreassay
  # were queued before this and keep their second-pass arrays (names *_p2).
  C2=$(jid t434_g_core_${V}_s${k}_p2)
  [ -n "$C2" ] || C2=$(q t434_g_core_${V}_s${k}_sw 1 3 48:00:00 12000M - "afterany:$c1" "$H/logs/core_${V}_s$k.out" "CORE_STRIDE=$STRIDE" "second pass of the cores of $V seed $k as one sweeper job (adds only missing chromosomes)" \
    "$SWEEP 0 $((NT - 1)) $KIT/slurm/t434/finalboard_job.sh core $KIT $RUN $T $H/cores $TABLES $EV")
  # board (4)
  local PS=$H/icc/pred_store/${V}_trainonly/seed$k prev i p p2 all="" dp m m2
  prev=$(lane_get "$lane")
  dp="afterany:$trio_to${prev:+:$prev}"
  for i in 0 1 2 3 4 5 6 7; do
    p=$(q t434_g_icc_${V}_s${k}_p$i 1 8 12:00:00 32000M - "$dp" "$H/logs/icc_${V}_s$k.out" "ONION_SHARD=$i/8 ONION_REQUIRE_DONE=1" "board 4 predictions of $V seed $k, shard $i of 8" \
      "$KIT/slurm/onion_eval/predict.sh $KIT $RUN $EV $PS")
    all="$all:$p"
  done
  p2=$(q t434_g_icc_${V}_s${k}_psw 1 8 24:00:00 32000M - "afterany$all" "$H/logs/icc_${V}_s$k.out" "SWEEP_VAR=ONION_SHARD SWEEP_SUFFIX=/8 ONION_REQUIRE_DONE=1" "second pass of the 8 shards of $V seed $k as one sweeper job (stores only missing requests)" \
    "$SWEEP 0 7 $KIT/slurm/onion_eval/predict.sh $KIT $RUN $EV $PS")
  all="$all:$p2"
  local menv="ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$PS ONION_REFS_FROM=$BASELINES ONION_SCORE_WORKERS=16"
  local mcmd="$KIT/slurm/onion_eval/score.sh $KIT $EV $RUN/p256_sv run $RUN"
  m=$(q t434_g_icc_${V}_s${k}_metrics 1 20 4:00:00 80000M - "afterany${all}" "$H/logs/icc_${V}_s$k.out" "$menv" "board 4 scores of $V seed $k -> runs/${V}_trainonly/seed$k/p256_sv/scores.json; removes the store" "$mcmd")
  m2=$(q t434_g_icc_${V}_s${k}_metrics_p2 1 20 8:00:00 80000M - "afternotok:$m" "$H/logs/icc_${V}_s$k.out" "$menv" "second pass of the board 4 scores, only if the first failed" "$mcmd")
  local cl
  cl=$(q t434_g_icc_${V}_s${k}_clean 1 1 3:00:00 4000M - "afterany:$m:$m2" "$H/logs/icc_${V}_s$k.out" - "removes the board 4 store of $V seed $k when scored, else packs it into one tar" \
    "$KIT/slurm/t434/holiday_clean.sh $PS $RUN/p256_sv")
  lane_set "$lane" "$cl"
}

variant() {  # variant <variant> <seeds csv>
  local V=$1 seeds=$2 k tails="" srcs="" B=$H/board/$1 RN=${1}_trainonly
  for k in ${seeds//,/ }; do
    model "$V" "$k" 0; NMODEL=$((NMODEL + 1))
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
  mn=$(q t434_g_mean_$V 1 2 6:00:00 8000M - "afterany$tails" "$LG" - "seed mean of the cores of $V (seeds $seeds)" "$mcmd")
  mn2=$(q t434_g_mean_${V}_p2 1 2 10:00:00 8000M - "afternotok:$mn" "$LG" - "second pass of the seed mean, only if the first failed" "$mcmd")
  local fenv="STEPS=blend KIT=$KIT FUSED=$B/fused WEIGHT=$WEIGHT TABLES=$TABLES AVERAGE=$AVERAGE"
  local bcmd="$KIT/slurm/t434/fusion_job.sh $H/cores $RN val all $T"
  local ecmd="$KIT/slurm/t434/finalboard_job.sh entries $KIT $B $srcs $T $TABLES $AVGCTL $RECIPE_SHA"
  local ccmd="$KIT/slurm/t434/finalboard_job.sh collects $KIT $B $NT"
  local prevco; prevco=$(lane_get board)   # one variant at a time in the board phase (unpacked entries: file count)
  bl=$(q t434_g_blend_$V $NT 4 $bh:00:00 16000M "$arr" "afterany:$mn:$mn2${prevco:+:$prevco}" "$LG" "$fenv" "blend of every source of $V with the final ridge, model share $WEIGHT, mean-matched" "$bcmd")
  en=$(q t434_g_entries_$V $NT 5 $eh:00:00 20000M "$arr" "afterany:$bl" "$LG" "ENTRY_KEEP_RAW=0" "validation board of $V: recipe v2, model alone and blend, each seed and the seed mean" "$ecmd")
  co=$(q t434_g_collect_$V 1 2 1:00:00 8000M - "afterany:$en" "$LG" "COLLECT_PACK=1" "board files of $V -> board/$V/BOARDS.tsv" "$ccmd")
  bl=$(q t434_g_blend_${V}_c2 1 4 48:00:00 16000M - "afternotok:$co" "$LG" "$fenv" "second chain, only if the collect failed: blend as one sweeper job (finished work is skipped)" "$SWEEP 0 $((NT - 1)) $bcmd")
  en=$(q t434_g_entries_${V}_c2 1 5 48:00:00 20000M - "afterany:$bl" "$LG" "ENTRY_KEEP_RAW=0" "second chain: entries as one sweeper job (a scored track is skipped)" "$SWEEP 0 $((NT - 1)) $ecmd")
  co=$(q t434_g_collect_${V}_c2 1 2 1:00:00 8000M - "afterany:$en" "$LG" "COLLECT_PACK=1" "second chain: board files of $V" "$ccmd")
  lane_set board "$co"
}

full() {
  local spec V seeds
  NMODEL=$( [ -f "$LANES" ] && wc -l < "$LANES" | tr -d ' ' || echo 0 ); TV_TRIOS=""
  if [ "$DRY" != 1 ]; then
    local got; got=$(remote "sha256sum $EV $KIT/cruxvault/results/t434/recipe/recipe_v2.json" | awk '$1 ~ /^[0-9a-f]+$/ && length($1) == 64 {print $1}' | tr '\n' ' ')
    [ "$got" = "$EV_SHA $RECIPE_SHA " ] || die "eval set or the kit's recipe has another sha256: $got"
    remote "test -s $AVGCTL && test -d $RIDGE/pred/full/counts && test -d $BASELINES && test -s $T && test -s $TT" || die "a shared input is missing on Fir"
    local tot; tot=$(DRY_RUN=1 bash "${BASH_SOURCE[0]}" full "$1" 2>&1 >/dev/null | awk '/^DRY \+/{x = $2; sub(/^\+/, "", x); sub(/:$/, "", x); t += x} END{print t + 0}')
    [[ "$tot" =~ ^[0-9]+$ ]] || die "the dry run gave no total"
    echo "gate: +$tot CPU-h for '$1'" >&2
    gate "$tot"; GATED=1
  fi
  for spec in $1; do
    V=${spec%%:*}
    [ "$DRY" = 1 ] || remote "test -s $CFG/${V}_trainonly.json && test -s $CFG/${V}_trainval.json" || die "$V: no config in the kit"
    variant "$V" "${spec#*:}"
  done
  echo "TRAINVAL$TV_TRIOS"
}

# extra3 <variant>: seed 2 of a variant already queued with seeds 0 and 1 (coordinator, after the PI
# raised the limit): its trainings, cores and board (4) row as any model; then the 3-seed mean in a
# second core store $H/cores3 (links to the three seeds' cores, so the 2-seed mean in $H/cores is
# never overwritten) and a board $H/board/<variant>_3seed with the sources seed2 and the 3-seed mean.
extra3() {
  local V=$1 RN=${1}_trainonly B=$H/board/${1}_3seed S3=$H/cores3 d0 d1 k
  d0=$(jid t434_g_core_${V}_s0_p2); d1=$(jid t434_g_core_${V}_s1_p2)
  [ -n "$d0" ] || d0=$(jid t434_g_core_${V}_s0_sw); [ -n "$d1" ] || d1=$(jid t434_g_core_${V}_s1_sw)
  [ -n "$d0" ] && [ -n "$d1" ] || die "$V: the cores of seeds 0 and 1 are not in the ledger"
  model "$V" 2 0
  local tails=":$C2:$d0:$d1" srcs=seed2,ens_arithmetic
  if [ "$DRY" != 1 ]; then
    remote "mkdir -p $S3/$RN $B/fused/_ridge/$RN && for k in 0 1 2; do ln -sfn $H/cores/$RN/seed\$k $S3/$RN/seed\$k; done && ln -sfn $RIDGE $B/fused/_ridge/$RN/val && for s in ${srcs//,/ }; do mkdir -p $B/view/\${s}_alone/$RR $B/view/\${s}_blend/$RR && ln -sfn $S3/$RN/\$s $B/view/\${s}_alone/$RR/ens_arithmetic && ln -sfn $B/fused/$RN/\$s $B/view/\${s}_blend/$RR/ens_arithmetic && mkdir -p $B/score_cache $B/entry/\${s}_alone $B/entry/\${s}_blend && ln -sfn $B/score_cache $B/entry/\${s}_alone/score_cache && ln -sfn $B/score_cache $B/entry/\${s}_blend/score_cache; done"
  fi
  local bh=3 eh=2 mn mn2 bl en co arr="0-$((NT - 1))%12" LG=$H/logs/board_${V}_3seed.out prevco
  local mcmd="$KIT/slurm/t434/core_job.sh mean $KIT $S3 $RN 0,1,2 val arithmetic"
  mn=$(q t434_g_mean3_$V 1 2 6:00:00 8000M - "afterany$tails" "$LG" - "3-seed mean of the cores of $V (seeds 0,1,2)" "$mcmd")
  mn2=$(q t434_g_mean3_${V}_p2 1 2 10:00:00 8000M - "afternotok:$mn" "$LG" - "second pass of the 3-seed mean, only if the first failed" "$mcmd")
  local fenv="STEPS=blend KIT=$KIT FUSED=$B/fused WEIGHT=$WEIGHT TABLES=$TABLES AVERAGE=$AVERAGE"
  local bcmd="$KIT/slurm/t434/fusion_job.sh $S3 $RN val all $T"
  local ecmd="$KIT/slurm/t434/finalboard_job.sh entries $KIT $B $srcs $T $TABLES $AVGCTL $RECIPE_SHA"
  local ccmd="$KIT/slurm/t434/finalboard_job.sh collects $KIT $B $NT"
  prevco=$(lane_get board)
  bl=$(q t434_g_blend3_$V $NT 4 $bh:00:00 16000M "$arr" "afterany:$mn:$mn2${prevco:+:$prevco}" "$LG" "$fenv" "blend of every source of the 3-seed store of $V with the final ridge, model share $WEIGHT" "$bcmd")
  en=$(q t434_g_entries3_$V $NT 5 $eh:00:00 20000M "$arr" "afterany:$bl" "$LG" "ENTRY_KEEP_RAW=0" "validation board of $V: recipe v2, model alone and blend, seed 2 and the 3-seed mean" "$ecmd")
  co=$(q t434_g_collect3_$V 1 2 1:00:00 8000M - "afterany:$en" "$LG" "COLLECT_PACK=1" "board files of $V, seed 2 and 3-seed mean -> board/${V}_3seed/BOARDS.tsv" "$ccmd")
  bl=$(q t434_g_blend3_${V}_c2 1 4 48:00:00 16000M - "afternotok:$co" "$LG" "$fenv" "second chain, only if the collect failed: blend as one sweeper job" "$SWEEP 0 $((NT - 1)) $bcmd")
  en=$(q t434_g_entries3_${V}_c2 1 5 48:00:00 20000M - "afterany:$bl" "$LG" "ENTRY_KEEP_RAW=0" "second chain: entries as one sweeper job" "$SWEEP 0 $((NT - 1)) $ecmd")
  co=$(q t434_g_collect3_${V}_c2 1 2 1:00:00 8000M - "afterany:$en" "$LG" "COLLECT_PACK=1" "second chain: board files of $V, 3 seeds" "$ccmd")
  lane_set board "$co"
}

extra() {   # extra "<variant> ..."
  local V
  TV_TRIOS=""
  if [ "$DRY" != 1 ]; then
    local tot; tot=$(DRY_RUN=1 bash "${BASH_SOURCE[0]}" extra "$1" 2>&1 >/dev/null | awk '/^DRY \+/{x = $2; sub(/^\+/, "", x); sub(/:$/, "", x); t += x} END{print t + 0}')
    [[ "$tot" =~ ^[0-9]+$ ]] && [ "$tot" -gt 0 ] || die "the dry run gave no total"
    echo "gate: +$tot CPU-h for seed 2 of '$1'" >&2
    gate "$tot"; GATED=1
  fi
  for V in $1; do extra3 "$V"; done
  echo "TRAINVAL$TV_TRIOS"
}

pack() {   # the last job: packs every core store into one tar per source, behind the board lane and every core job
  local prevco deps; prevco=$(lane_get board)
  deps=$(awk -F'\t' 'NR>1 && $1 ~ /^t434_g_(core_.*_(p2|sw)|collect.*_c2|mean.*_p2)$/{printf ":%s", $3}' "$L")
  q t434_g_packcores 1 1 24:00:00 4000M - "afterany${deps}${prevco:+:$prevco}" "$H/logs/packcores.out" - "packs every core store (92 files a source) into one tar a source; removes a folder only after its tar verifies" \
    "$KIT/slurm/t434/gz2_pack_cores.sh $H/cores $H/cores3" >/dev/null
}

case "${1:-}" in
  kit) kit ;;
  guard) guard ;;
  pack) pack ;;
  extra) extra "${2:?\"<variant> ...\"}" ;;
  full) full "${2:?\"<variant>:<seeds> ...\"}" ;;
  *) die "usage: submit_gz2.sh kit | guard | full \"<variant>:<seeds> ...\"" ;;
esac
