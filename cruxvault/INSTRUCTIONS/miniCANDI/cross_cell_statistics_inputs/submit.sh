#!/bin/bash
# Submit one step of the cross-cell statistics lead on Fir, from this folder (laptop).
#   bash submit.sh timing     the statistics files of chr21 only, all 35 assays, one job (the cost probe)
#   bash submit.sh build      the genome-wide statistics files: 12 array tasks of 3 assays (TL=h:mm:ss)
#   bash submit.sh smoke      two smoke tasks (mean+std, median+IQR); DEP=<job id> waits for the build
#   bash submit.sh full       per variant: training -> cores on chr8 and chr21; then scoring (TL_TRAIN=h:mm:ss)
#   DRY_RUN=1 prints the sbatch lines. SUFFIX=<s> gives a fresh job name for a retry.
# Every job is recorded in JOBS.tsv; a recorded name is refused; the cap of 230 CPU-h reserved
# (tasks x CPUs x time limit) is checked before each submission.
set -euo pipefail
cd "$(dirname "$0")"
H=fir
W=/scratch/mforooz/t434/leads/xcell-stats
KIT=/project/def-maxwl/mforooz/onion_kit/T434LXCELLSTATS
T13=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
JOBS=JOBS.tsv
CAPMAX=265   # raised from 230 by the coordinator on 2026-12-19 for one rerun of the missing predictions
EXCL=fc30556,fc30557,fc30606,fc30625,fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30558,fc30132
DRY=${DRY_RUN:-0}; SX=${SUFFIX:-}
JB=$W/code/job.sh
die() { echo "submit: $*" >&2; exit 2; }
remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
recorded() { awk -F'\t' -v n="$1" 'NR>1 && $1==n{print $3}' "$JOBS" | tail -1; }
used() { awk -F'\t' 'NR>1{s+=$7} END{print s+0}' "$JOBS"; }
upload() {
  [ "$DRY" = 1 ] && return 0
  remote "mkdir -p $W/code $W/logs $W/cores $W/score $W/stats"
  rsync -a -e 'ssh -o BatchMode=yes' job.sh smoke_check.py score_v.py targets.tsv config_meanstd.json \
    config_medianiqr.json "$H:$W/code/" || die "upload failed"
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
  local id
  id=$(remote "cd $W && $line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "$name: sbatch gave '$id'"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "$arr" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id (+$cap CPU-h, reserved now $(used))"
}
case "${1:-}" in
  timing)
    upload
    submit "t434_xcell-stats_timing$SX" - 1 1 "${TL:-0:25:00}" 4000M "" "$JB" build 35 "$W/stats_chr21" chr21 ;;
  build)
    upload
    submit "t434_xcell-stats_build$SX" "${TASKS:-0-11}" "${NTASKS:-12}" 1 "${TL:?TL}" 4000M "" "$JB" build 3 "$W/stats" ;;
  smoke)
    upload
    ST=$(awk -F'\t' 'NR>1 && $4=="H3K9ac"{print NR-2; exit}' targets.tsv)
    [ -n "$ST" ] || die "no H3K9ac target"
    X=""; [ -z "${DEP:-}" ] || X="--kill-on-invalid-dep=yes --dependency=afterok:$DEP"
    for V in meanstd medianiqr; do
      submit "t434_xcell-stats_smoke_$V$SX" - 1 4 "${TL:-0:45:00}" 16000M "$X" "$JB" smoke "$V" "$ST"
    done ;;
  full)
    upload
    for V in ${VARIANTS:-meanstd medianiqr}; do
      RUN=$W/runs/base_mm_nd_xstats_$V/seed0
      [ "$DRY" = 1 ] || remote "mkdir -p $RUN"
      submit "t434_xcell-stats_train_$V$SX" - 1 12 "${TL_TRAIN:?TL_TRAIN}" 48000M "--output=$RUN/train_%j.out" \
        "$KIT/slurm/minicandi/train.sh" "$KIT" "$W/code/config_$V.json" "$T13" 0 "$RUN" cpu
      TR=$(recorded "t434_xcell-stats_train_$V$SX")
      submit "t434_xcell-stats_predict_$V$SX" "0-10%6" 11 2 "${TL_PRED:?TL_PRED}" 8000M \
        "--kill-on-invalid-dep=yes --dependency=afterok:${TR:-0}" "$JB" predict "$V" 4
      P="${P:-}:$(recorded "t434_xcell-stats_predict_$V$SX")"
    done
    submit "t434_xcell-stats_score$SX" "0-3" 4 "${CPU_SCORE:-1}" "${TL_SCORE:?TL_SCORE}" 4000M "--dependency=afterany$P" "$JB" score 11 ;;
  scoretest)
    upload
    submit "t434_xcell-stats_scoretest$SX" - 1 2 "${TL:-0:20:00}" 8000M "" "$JB" scoretest ;;
  rerun)      # MS=<indices> MI=<indices>: one target per task for the cores that are missing, then scoring
    upload
    P=""
    for V in meanstd medianiqr; do
      IDS=$MS; [ "$V" = meanstd ] || IDS=$MI
      N=$(echo "$IDS" | tr ',' '\n' | wc -l | tr -d ' ')
      submit "t434_xcell-stats_predict_${V}_r2" "$IDS%6" "$N" 2 "${TL_PRED:?TL_PRED}" 8000M "" "$JB" predict "$V" 1
      P="$P:$(recorded "t434_xcell-stats_predict_${V}_r2")"
    done
    submit "t434_xcell-stats_score_r2" "0-3" 4 1 "${TL_SCORE:?TL_SCORE}" 4000M "--dependency=afterany$P" "$JB" score 11 ;;
  *) die "mode: timing, build, smoke or full" ;;
esac
