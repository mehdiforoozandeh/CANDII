#!/bin/bash
# t434 lead "attention inside the model" (slug attn-inmodel). Runs on the laptop, from the lead's
# worktree. Compute cap of the lead: 220 CPU-h reserved (tasks x CPUs x time limit).
#
#   bash slurm/t434/submit_attn_inmodel.sh smoke     300 training steps with the panel: time per step, memory
#   bash slurm/t434/submit_attn_inmodel.sh probe     after smoke: predict 1 target from the smoke checkpoint
#                                                    (time), and predict 1 target of the unchanged model
#                                                    seed 0 with this kit and compare with the stored core
#   bash slurm/t434/submit_attn_inmodel.sh train     the full run, seed 0 (TRAIN_TIME, TRAIN_CPUS)
#   bash slurm/t434/submit_attn_inmodel.sh predict   cores of the 43 validation targets, pilot chromosomes
#   bash slurm/t434/submit_attn_inmodel.sh score     pilot board: attention model, unchanged model seed 0,
#                                                    each blended with the ridge at model share 0.25, the
#                                                    ridge alone, and the unchanged model seeds 1 and 2
#                                                    (the seed-to-seed spread on the same board)
#   DRY_RUN=1 prints the sbatch lines. SUFFIX=<s> gives a fresh job name for a retry.
# Every job is recorded in cruxvault/results/t434/leads/attn-inmodel/JOBS.tsv; a recorded name is refused.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/${KITID:-T434LATTNINMODEL}
O=/project/def-maxwl/mforooz/ONION
T13=$O/tables/eic_v1_3
EV=$O/eval/eic_v1_3/evalset.json
X=/scratch/mforooz/t434/leads/attn-inmodel
W=/scratch/mforooz/t434/valboard
BASECORES=/scratch/mforooz/t434/cores
RIDGE=$W/cores_late/_ridge/base_mm_nd_trainonly/val
CFG=$KIT/tools/minicandi/configs/t434/attn_inmodel_trainonly.json
RUNNAME=attn_inmodel_trainonly
D=$REPO/cruxvault/results/t434/leads/attn-inmodel
JOBS=$D/JOBS.tsv
CAP=220
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
DRY=${DRY_RUN:-0}; SX=${SUFFIX:-}
PILOT=chr1,chr8,chr21
die() { echo "submit_attn_inmodel: $*" >&2; exit 2; }
remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
recorded() { [ -f "$JOBS" ] && awk -F'\t' -v n="$1" 'NR>1 && $1==n{print $3}' "$JOBS" | tail -1 || true; }
reserved() { [ -f "$JOBS" ] && awk -F'\t' 'NR>1{s+=$7} END{print s+0}' "$JOBS" || echo 0; }
submit() {  # submit <name> <array|-> <n tasks> <cpus> <time h:mm:ss> <mem> <extra sbatch> <env prefix> <command...>
  local name=$1 arr=$2 n=$3 cpus=$4 tl=$5 mem=$6 extra=$7 envs=$8; shift 8
  [ -z "$(recorded "$name")" ] || die "refused: $name is already in $JOBS"
  [ "${mem%M}" -le $((cpus * 4000)) ] || die "$name: mem $mem above 4000M x $cpus CPUs"
  local cap; cap=$(awk -v n="$n" -v c="$cpus" -v t="$tl" 'BEGIN{split(t, p, ":"); x = n * c * (p[1] + p[2] / 60 + p[3] / 3600); printf "%.1f", x}')
  awk -v a="$(reserved)" -v b="$cap" -v c="$CAP" 'BEGIN{exit !(a + b <= c)}' \
    || die "refused: $name (+$cap CPU-h) would pass the lead's cap ($(reserved) of $CAP reserved)"
  local a="" out="$X/logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$X/logs/%x_%A_%a.out"; }
  local line="$envs sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --job-name=$name $a --cpus-per-task=$cpus --time=$tl --mem=$mem $extra --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY (+$cap CPU-h; $(reserved) reserved) $line"; return; fi
  local id
  id=$(remote "mkdir -p $X/logs && $line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "$name: sbatch gave '$id'"
  mkdir -p "$D"
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "$arr" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id"
}
dep() { local e; e=$(recorded "$1"); [ -n "$e" ] && echo "--dependency=${2:-afterok}:$e" || echo ""; }
TRAINJ=$KIT/slurm/minicandi/train.sh
COREJ=$KIT/slurm/t434/core_job.sh
JB=$KIT/slurm/t434/attn_inmodel_job.sh
[ "$DRY" = 1 ] || remote "test -e $CFG && test -e $JB" || die "kit $KIT is missing (push it first)"
case "${1:-}" in
  smoke)
    OUT=$X/runs/attn_smoke$SX/seed0
    [ "$DRY" = 1 ] || remote "mkdir -p $OUT"
    submit "t434_attn-inmodel_smoke$SX" - 1 12 0:30:00 48000M "" "EXTRA_TRAIN_ARGS='--max-windows 2400'" \
      "$TRAINJ" "$KIT" "$CFG" "$T13" 0 "$OUT" cpu ;;
  probe)
    T=${PROBE_TASK:-0}
    submit "t434_attn-inmodel_probe_pred$SX" "$T" 1 2 1:00:00 8000M "$(dep "t434_attn-inmodel_smoke${SMOKE_SUFFIX:-}")" "" \
      "$COREJ" predict "$KIT" "$X/runs/attn_smoke${SMOKE_SUFFIX:-}/seed0" val "$PILOT" "$W/targets.tsv" "$X/cores_probe" "$T13" "$EV"
    submit "t434_attn-inmodel_probe_base$SX" "$T" 1 2 1:00:00 8000M "" "" \
      "$COREJ" predict "$KIT" "$O/runs_t434/base_mm_nd_trainonly/seed0" val "$PILOT" "$W/targets.tsv" "$X/cores_basecheck" "$T13" "$EV"
    submit "t434_attn-inmodel_probe_cmp$SX" "$T" 1 1 0:10:00 4000M "$(dep "t434_attn-inmodel_probe_base$SX")" "" \
      "$JB" cmp "$KIT" "$PILOT" "$X/cores_basecheck/base_mm_nd_trainonly/seed0/val" "$BASECORES/base_mm_nd_trainonly/seed0/val" ;;
  train)
    OUT=$X/runs/$RUNNAME/seed0
    C=${TRAIN_CPUS:-12}
    [ "$DRY" = 1 ] || remote "mkdir -p $OUT"
    submit "t434_attn-inmodel_train_s0$SX" - 1 "$C" "${TRAIN_TIME:?TRAIN_TIME h:mm:ss}" "$((C * 4000))M" "" "" \
      "$TRAINJ" "$KIT" "$CFG" "$T13" 0 "$OUT" cpu ;;
  predict)
    submit "t434_attn-inmodel_core_s0$SX" "${TASKS:-0-42}%12" "${NTASKS:-43}" 2 "${PRED_TIME:?PRED_TIME h:mm:ss}" 8000M \
      "$(dep "t434_attn-inmodel_train_s0${TRAIN_SUFFIX:-}")" "" \
      "$COREJ" predict "$KIT" "$X/runs/$RUNNAME/seed0" val "$PILOT" "$W/targets.tsv" "$X/cores" "$T13" "$EV" ;;
  score)
    # one-seed views: <view>/base_mm_nd_trainonly/ens_arithmetic/val -> that seed's cores
    [ "$DRY" = 1 ] || remote "set -e; for v in attn base_s0 base_s1 base_s2; do mkdir -p $X/views/\$v/base_mm_nd_trainonly/ens_arithmetic; done
      for k in 1 2; do ln -sfn $BASECORES/base_mm_nd_trainonly/seed\$k/val $X/views/base_s\$k/base_mm_nd_trainonly/ens_arithmetic/val; done
      ln -sfn $X/cores/$RUNNAME/seed0/val $X/views/attn/base_mm_nd_trainonly/ens_arithmetic/val
      ln -sfn $BASECORES/base_mm_nd_trainonly/seed0/val $X/views/base_s0/base_mm_nd_trainonly/ens_arithmetic/val"
    A="attn:1:$X/views/attn base_s0:1:$X/views/base_s0 attn_ridge_0.25:0.25:$X/views/attn base_s0_ridge_0.25:0.25:$X/views/base_s0 ridge:0:$X/views/base_s0 base_s1:1:$X/views/base_s1 base_s2:1:$X/views/base_s2"
    submit "t434_attn-inmodel_score$SX" "${TASKS:-0-42}%24" "${NTASKS:-43}" 2 "${SCORE_TIME:-0:15:00}" 8000M \
      "$(dep "t434_attn-inmodel_core_s0${CORE_SUFFIX:-}" afterany)" "" "$JB" score "$KIT" "$PILOT" pilot "'$A'" ;;
  *) die "usage: submit_attn_inmodel.sh smoke|probe|train|predict|score" ;;
esac
