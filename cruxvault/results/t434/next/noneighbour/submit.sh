#!/bin/bash
# Submit one step of the no-neighbor lead on Fir, from this folder (laptop).
#   bash submit.sh kit                 copy kit_T434F2 to scratch and overlay this branch's new files (no job)
#   bash submit.sh ridge <mode>        43 ridge fits on chr8 and chr21 (shipped | top5 | all | lowrank with RANK=k); TL, CPUS
#   bash submit.sh smoke               the smoke job
#   bash submit.sh train <arm> <seed>  training (waits on DEP when set), then 43 cores on chr8 and chr21
#   bash submit.sh score               the proxy scorer over every finished core (DEP=<ids a:b> waits, afterany; OUTDIR=<name> under the work folder, default score)
#   DRY_RUN=1 prints the sbatch lines. SUFFIX=<s> gives a fresh job name for a retry.
# Every sbatch first passes `python -m tools.t434.budget gate --add <cpus x hours>`, then the lead's
# own cap of 800 CPU-h reserved (JOBS.tsv); a recorded name is refused.
set -euo pipefail
cd "$(dirname "$0")"
REPO=$(cd ../../../../.. && pwd)
H=fir
W=/scratch/mforooz/t434/next/noneighbour
KIT=$W/kit
SRC_KIT=/scratch/mforooz/t434/final/kit_T434F2
T13=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
JOBS=JOBS.tsv
CAPMAX=800
EXCL=fc30315,fc30556,fc30557,fc30606,fc30625,fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30558,fc30132
DRY=${DRY_RUN:-0}; SX=${SUFFIX:-}
JB=$W/code/job.sh
PY=(env PYTHONPATH="$REPO/src:$REPO" /Users/mforooz/miniforge3/envs/candii/bin/python)
die() { echo "submit: $*" >&2; exit 2; }
remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
[ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
recorded() { awk -F'\t' -v n="$1" 'NR>1 && $1==n{print $3}' "$JOBS" | tail -1; }
# reserved CPU-h: the sum of cpu_h_cap, or USED_CPU_H (measured use of finished jobs + caps of live ones)
used() { [ -n "${USED_CPU_H:-}" ] && echo "$USED_CPU_H" || awk -F'\t' 'NR>1{s+=$7} END{print s+0}' "$JOBS"; }
upload() {
  [ "$DRY" = 1 ] && return 0
  remote "mkdir -p $W/code/configs $W/logs $W/cores $W/score $W/ridge $W/runs $W/smoke"
  rsync -a -e 'ssh -o BatchMode=yes' job.sh smoke_check.py score_v.py targets.tsv "$H:$W/code/" || die "upload failed"
  rsync -a -e 'ssh -o BatchMode=yes' configs/ "$H:$W/code/configs/" || die "upload failed"
}
submit() {  # submit <name> <array|-> <n tasks> <cpus> <time h:mm:ss> <mem> <extra sbatch> <command...>
  local name=$1 arr=$2 n=$3 cpus=$4 tl=$5 mem=$6 extra=$7; shift 7
  [ -z "$(recorded "$name")" ] || die "refused: $name is already in $JOBS"
  [ "${mem%M}" -le $((cpus * 4000)) ] || die "$name: mem $mem above 4000M x $cpus CPUs"
  local cap; cap=$(awk -v n="$n" -v c="$cpus" -v t="$tl" 'BEGIN{split(t, p, ":"); x = n * c * (p[1] + p[2] / 60 + p[3] / 3600); printf "%.1f", x}')
  awk -v u="$(used)" -v c="$cap" -v m="$CAPMAX" 'BEGIN{exit !(u + c <= m)}' \
    || die "$name: +$cap CPU-h would pass the lead cap of $CAPMAX (reserved so far $(used))"
  local a="" out="$W/logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$W/logs/%x_%A_%a.out"; }
  local line="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --job-name=$name $a --cpus-per-task=$cpus --time=$tl --mem=$mem --output=$out $extra $*"
  if [ "$DRY" = 1 ]; then echo "DRY (+$cap CPU-h, reserved so far $(used)) $line"; return; fi
  (cd "$REPO" && "${PY[@]}" -m tools.t434.budget gate --add "$cap") || die "budget gate refused $name"
  local id
  id=$(remote "cd $W && $line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "$name: sbatch gave '$id'"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "$arr" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id (+$cap CPU-h, reserved now $(used))"
}
N=$(($(wc -l < targets.tsv) - 1))
case "${1:-}" in
  kit)
    remote "mkdir -p $W && test -d $KIT/tools || cp -r $SRC_KIT $KIT"
    (cd "$REPO" && rsync -aR -e 'ssh -o BatchMode=yes' tools/minicandi/lxs_head.py tools/t434/nn_ridge.py \
       tests/test_minicandi_lxs_head.py tests/test_t434_nn_ridge.py "$H:$KIT/") || die "overlay failed"
    remote "cd $KIT && sha256sum tools/minicandi/lxs_head.py tools/t434/nn_ridge.py && git -C $KIT rev-parse HEAD 2>/dev/null; cat $KIT/.kit_stamp 2>/dev/null | head -5"
    upload ;;
  ridge)
    M=${2:?mode}
    upload
    submit "t434_nn_ridge_$M$SX" "${TASKS:-0-$((N - 1))}%12" "${NTASKS:-$N}" "${CPUS:-1}" "${TL:?TL}" "$(( ${CPUS:-1} * 4000 ))M" "" "$JB" ridge "$M" ${RANK:-} ;;
  smoke)
    upload
    ST=$(awk -F'\t' 'NR>1 && $4=="H3K9ac"{print NR-2; exit}' targets.tsv)
    submit "t434_nn_smoke$SX" - 1 6 "${TL:-1:00:00}" 24000M "" "$JB" smoke "$ST" ;;
  train)
    V=${2:?arm}; S=${3:?seed}
    upload
    RUN=$W/runs/$V/seed$S
    [ "$DRY" = 1 ] || remote "mkdir -p $RUN"
    X=""; [ -z "${DEP:-}" ] || X="--kill-on-invalid-dep=yes --dependency=afterok:$DEP"
    submit "t434_nn_train_${V}_s$S$SX" - 1 12 "${TL_TRAIN:-6:30:00}" 48000M "--output=$RUN/train_%j.out $X" \
      "$KIT/slurm/minicandi/train.sh" "$KIT" "$W/code/configs/$V.json" "$T13" "$S" "$RUN" cpu
    TR=$(recorded "t434_nn_train_${V}_s$S$SX")
    submit "t434_nn_predict_${V}_s$S$SX" "0-$((N - 1))%12" "$N" 2 "${TL_PRED:-0:40:00}" 8000M \
      "--kill-on-invalid-dep=yes --dependency=afterok:${TR:-0}" "$JB" predict "$V" "$S" ;;
  predict)    # TASKS=<indices>: cores that are missing, one target per task
    V=${2:?arm}; S=${3:?seed}
    upload
    NT=$(echo "${TASKS:?TASKS}" | tr ',' '\n' | wc -l | tr -d ' ')
    submit "t434_nn_predict_${V}_s$S$SX" "$TASKS%12" "$NT" 2 "${TL_PRED:-0:40:00}" 8000M "" "$JB" predict "$V" "$S" ;;
  score)
    upload
    X=""; [ -z "${DEP:-}" ] || X="--dependency=afterany:$DEP"
    submit "t434_nn_score$SX" "0-10" 11 1 "${TL:-0:45:00}" 4000M "$X" "$JB" score 4 "${OUTDIR:-score}" ;;
  *) die "mode: kit, ridge, smoke, train, predict or score" ;;
esac
