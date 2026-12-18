#!/bin/bash
# t434 lead "bigger model": one seed of the base model at about 4 M parameters, scored on the
# pilot chromosomes beside the unchanged model. Runs on the laptop from this worktree.
#
#   KITID=<kit> bash slurm/t434/submit_lead_bigger_model.sh <stage>
#     probe        train the 4 M model for 4,000 windows (500 steps) on 12 CPUs: time per step
#     probepred    predict target 0 on the pilot chromosomes from the probe checkpoint: time per target
#     probescore   score target 0 for the base arms: time per arm
#     train        the full run: config lead_bigger_model_p4x.json, seed 0, 12 CPUs, no GPU
#     predict      core predict of the 43 validation targets on chr1, chr8, chr21 (afterok train)
#     scorebase    pilot board, base arms (ensemble, seeds 0 to 2, seed 0 without shrinkage)
#     scorebig     pilot board, the 4 M arms (afterok predict)
#   The remote shell gets PRE (e.g. an export) before sbatch, since sbatch --export=ALL reads the
#   remote environment, not this one.
#   Environment: DRY_RUN=1 prints the sbatch lines. SUFFIX=<s> gives a fresh job name for a retry.
#   TRAIN_TIME, PRED_TIME, SCORE_TIME override the time limits once the probes are read.
#
# The lead's hard cap is 300 CPU-h reserved (tasks x CPUs x time limit). Every submission adds its
# reservation to the sum over cruxvault/results/t434/leads/bigger-model/JOBS.tsv and refuses when
# the sum would pass the cap. A recorded job name is refused.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
CAP_TOTAL=300
KIT=/project/def-maxwl/mforooz/onion_kit/${KITID:?set KITID}
O=/project/def-maxwl/mforooz/ONION
TABLES=$O/tables/eic_v1_3
EVALSET=$O/eval/eic_v1_3/evalset.json
L=/scratch/mforooz/t434/leads/bigger-model
W=/scratch/mforooz/t434/valboard
CORES=/scratch/mforooz/t434/cores/base_mm_nd_trainonly
CFG=$KIT/tools/minicandi/configs/t434/lead_bigger_model_p4x.json
RUN=$L/runs/big_p4x/seed0
PROBE=$L/runs/big_p4x_probe/seed0
STORE=$L/cores
D=$REPO/cruxvault/results/t434/leads/bigger-model
JOBS=$D/JOBS.tsv
PILOT=chr1,chr8,chr21
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
DRY=${DRY_RUN:-0}; SX=${SUFFIX:-}
JB=$KIT/slurm/t434/lead_bigger_model_job.sh
CJ=$KIT/slurm/t434/core_job.sh
die() { echo "submit_lead_bigger_model: $*" >&2; exit 2; }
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
submit() {  # submit <name> <array|-> <n tasks> <cpus> <time h:mm:ss> <mem> <extra sbatch> <command...>
  local name=$1 arr=$2 n=$3 cpus=$4 tl=$5 mem=$6 extra=$7; shift 7
  [ -z "$(recorded "$name")" ] || die "refused: $name is already in $JOBS"
  [ "${mem%M}" -le $((cpus * 4000)) ] || die "$name: mem $mem above 4000M x $cpus CPUs"
  local cap; cap=$(awk -v n="$n" -v c="$cpus" -v t="$tl" 'BEGIN{split(t, p, ":"); x = n * c * (p[1] + p[2] / 60 + p[3] / 3600); printf "%d", (x == int(x)) ? x : int(x) + 1}')
  local sum; sum=$(reserved)
  [ $((sum + cap)) -le $CAP_TOTAL ] || die "refused: $name adds $cap CPU-h to $sum reserved; the cap is $CAP_TOTAL"
  local a="" out="$L/logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$L/logs/%x_%A_%a.out"; }
  local line="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --job-name=$name $a --cpus-per-task=$cpus --time=$tl --mem=$mem $extra --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY (+$cap CPU-h, $sum reserved) ${PRE:-} $line"; return; fi
  local id
  id=$(remote "mkdir -p $L/logs && cd $L && ${PRE:-} $line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "$name: sbatch gave '$id'"
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "$arr" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id ($((sum + cap)) of $CAP_TOTAL CPU-h reserved)"
}
dep() { local e; e=$(recorded "$1"); [ -n "$e" ] && echo "--dependency=afterok:$e --kill-on-invalid-dep=yes" || echo ""; }
view() {  # view <name> <core folder>: $L/views/<name>/base_mm_nd_trainonly/ens_arithmetic -> folder
  echo "mkdir -p $L/views/$1/base_mm_nd_trainonly && ln -sfn $2 $L/views/$1/base_mm_nd_trainonly/ens_arithmetic"
}
TG=$W/targets.tsv
NT=43
BASE_ARMS="base_ens:$L/views/base_ens:fit base_s0:$L/views/base_s0:fit base_s1:$L/views/base_s1:fit base_s2:$L/views/base_s2:fit base_s0_norho:$L/views/base_s0:none"
BIG_ARMS="big_s0:$L/views/big_s0:fit big_s0_norho:$L/views/big_s0:none"
case "${1:-}" in
  probe)
    remote "test -e $CFG && test -x $KIT/slurm/minicandi/train.sh" || die "kit $KIT lacks the config or train.sh (push the kit)"
    [ "$DRY" = 1 ] || remote "mkdir -p $PROBE"
    PRE="export EXTRA_TRAIN_ARGS='--max-windows 4000';" submit "t434_bigger-model_probe$SX" - 1 12 0:45:00 48000M "" \
      "$KIT/slurm/minicandi/train.sh" "$KIT" "$CFG" "$TABLES" 0 "$PROBE" cpu ;;
  probepred)
    submit "t434_bigger-model_probepred$SX" 0 1 2 1:00:00 8000M "$(dep "t434_bigger-model_probe${PROBE_SUFFIX:-}")" \
      "$CJ" predict "$KIT" "$PROBE" val "$PILOT" "$TG" "$L/probe_cores" "$TABLES" "$EVALSET" ;;
  probescore)
    [ "$DRY" = 1 ] || remote "$(view base_ens $CORES/ens_arithmetic) && $(view base_s0 $CORES/seed0) && $(view base_s1 $CORES/seed1) && $(view base_s2 $CORES/seed2)"
    submit "t434_bigger-model_probescore$SX" 0 1 2 0:40:00 8000M "" "$JB" score "$KIT" "$PILOT" "'$BASE_ARMS'" ;;
  train)
    [ "$DRY" = 1 ] || remote "mkdir -p $RUN"
    submit "t434_bigger-model_train$SX" - 1 12 "${TRAIN_TIME:-11:00:00}" 48000M "" \
      "$KIT/slurm/minicandi/train.sh" "$KIT" "$CFG" "$TABLES" 0 "$RUN" cpu ;;
  predict)
    submit "t434_bigger-model_predict$SX" "0-$((NT - 1))%12" $NT 2 "${PRED_TIME:-1:00:00}" 8000M \
      "$(dep "t434_bigger-model_train${TRAIN_SUFFIX:-}")" \
      "$CJ" predict "$KIT" "$RUN" val "$PILOT" "$TG" "$STORE" "$TABLES" "$EVALSET" ;;
  scorebase)
    submit "t434_bigger-model_scorebase$SX" "1-$((NT - 1))%12" $((NT - 1)) 2 "${SCORE_TIME:-0:30:00}" 8000M "" \
      "$JB" score "$KIT" "$PILOT" "'$BASE_ARMS'" ;;
  scorebig)
    [ "$DRY" = 1 ] || remote "$(view big_s0 $STORE/big_p4x/seed0)"
    submit "t434_bigger-model_scorebig$SX" "0-$((NT - 1))%12" $NT 2 "${SCORE_TIME:-0:20:00}" 8000M \
      "$(dep "t434_bigger-model_predict${PREDICT_SUFFIX:-}")" "$JB" score "$KIT" "$PILOT" "'$BIG_ARMS'" ;;
  *) die "usage: KITID=<kit> submit_lead_bigger_model.sh probe|probepred|probescore|train|predict|scorebase|scorebig" ;;
esac
