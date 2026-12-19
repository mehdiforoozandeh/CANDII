#!/bin/bash
# t434 cross-cell attention against the ridge blend (PI order 2026-12-18). Runs on the laptop.
#
#   bash slurm/t434/submit_xcell_attn.sh push           copy tools/t434/xcell_attn.py and the job to Fir
#   bash slurm/t434/submit_xcell_attn.sh fit            prep + train 3 variants + predict pilot chromosomes
#   bash slurm/t434/submit_xcell_attn.sh score          pilot board: every arm, 43 targets (after fit)
#   VARIANT=<v> bash slurm/t434/submit_xcell_attn.sh gw        genome-wide prediction of one variant
#   VARIANT=<v> WEIGHTS="0.25 0" bash slurm/t434/submit_xcell_attn.sh board   genome-wide frozen scorer
#   VARIANT=<v> WEIGHTS="0.25 0" bash slurm/t434/submit_xcell_attn.sh collect
#   DRY_RUN=1 ... prints the sbatch lines. SUFFIX=<s> gives a fresh job name for a retry.
#
# Every submission passes `tools.t434.budget gate` first and is recorded in
# cruxvault/results/t434/xcell_attn/JOBS.tsv; a recorded name is refused.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/${KITID:-T434C30}
X=/scratch/mforooz/t434/xcell_attn
W=/scratch/mforooz/t434/valboard
RIDGE=$W/cores_late/_ridge/base_mm_nd_trainonly/val
D=$REPO/cruxvault/results/t434/xcell_attn
JOBS=$D/JOBS.tsv
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
PY=(env PYTHONPATH="$REPO/src:$REPO" /Users/mforooz/miniforge3/envs/candii/bin/python)
DRY=${DRY_RUN:-0}; SX=${SUFFIX:-}
JB=$X/code/xcell_attn_job.sh
die() { echo "submit_xcell_attn: $*" >&2; exit 2; }
remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
recorded() { [ -f "$JOBS" ] && awk -F'\t' -v n="$1" 'NR>1 && $1==n{print $3}' "$JOBS" | tail -1 || true; }
submit() {  # submit <name> <array|-> <n tasks> <cpus> <time h:mm:ss> <mem> <extra sbatch> <command...>
  local name=$1 arr=$2 n=$3 cpus=$4 tl=$5 mem=$6 extra=$7; shift 7
  [ -z "$(recorded "$name")" ] || die "refused: $name is already in $JOBS"
  [ "${mem%M}" -le $((cpus * 4000)) ] || die "$name: mem $mem above 4000M x $cpus CPUs"
  local cap; cap=$(awk -v n="$n" -v c="$cpus" -v t="$tl" 'BEGIN{split(t, p, ":"); x = n * c * (p[1] + p[2] / 60 + p[3] / 3600); printf "%d", (x == int(x)) ? x : int(x) + 1}')
  local a="" out="$X/logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$X/logs/%x_%A_%a.out"; }
  local line="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --job-name=$name $a --cpus-per-task=$cpus --time=$tl --mem=$mem $extra --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY budget gate --add $cap; $line"; return; fi
  (cd "$REPO" && "${PY[@]}" -m tools.t434.budget gate --add "$cap") \
    || die "budget gate refused $name (+$cap CPU-h); nothing submitted"
  local id
  id=$(remote "mkdir -p $X/logs && $line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "$name: sbatch gave '$id'"
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "$arr" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id"
}
dep() { local e; e=$(recorded "$1"); [ -n "$e" ] && echo "--dependency=afterok:$e" || echo ""; }
arms() {  # arms <pred folder prefix> <variants> <weights>: the attention arms
  local out="" v w
  for v in $2; do for w in $3; do out="$out attn_${v}_$w:$w:$X/$1_$v"; done; done
  echo "$out"
}
case "${1:-}" in
  push)
    remote "mkdir -p $X/code $X/logs"
    rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/t434/xcell_attn.py" "$REPO/tools/t434/ridge_split.py" "$REPO/slurm/t434/xcell_attn_job.sh" "$H:$X/code/"
    remote "test -d $KIT/tools/t406 && ls -l $X/code" ;;
  fit)
    submit "t434_xa_fit$SX" - 1 15 3:00:00 60000M "" "$JB" fit "$KIT" chr1,chr8,chr21 ;;
  score)
    A="model:1:- ridge_0.625:0.625:$RIDGE ridge_0.25:0.25:$RIDGE ridge_0:0:$RIDGE$(arms pred "${VARIANTS:-measured onto emb}" "0.625 0.25 0")"
    submit "t434_xa_score$SX" "0-42%24" 43 2 1:00:00 8000M "$(dep "t434_xa_fit${FIT_SUFFIX:-}")" "$JB" score "$KIT" chr1,chr8,chr21 pilot "'$A'" ;;
  split)
    A=""; for m in same_cell same_cell_average full nearest; do for w in 0.625 0.25 0; do A="$A split_${m}_$w:$w:$X/ridge_split/view_$m"; done; done
    submit "t434_xa_split$SX" "0-42%24" 43 6 0:40:00 24000M "" "$JB" split "$KIT" chr1,chr8,chr21 pilot "'${A# }'" ;;
  gw)
    V=${VARIANT:?VARIANT}
    submit "t434_xa_gw_$V$SX" "0-22%12" 23 6 1:00:00 24000M "" "$JB" predict "$KIT" "$V"
    submit "t434_xa_gwmerge_$V$SX" - 1 2 0:30:00 8000M "$(dep "t434_xa_gw_$V$SX")" "$JB" merge "$KIT" "$V" ;;
  board)
    V=${VARIANT:?VARIANT}
    A="${CONTROL-ridge_0.25:0.25:$RIDGE}$(arms gw "$V" "${WEIGHTS:-0.25 0}")"
    n=$(echo $A | wc -w)
    submit "t434_xa_board_$V$SX" "0-42%24" 43 5 "$(awk -v n="$n" 'BEGIN{m = 10 + 9 * n; printf "%d:%02d:00", m / 60, m % 60}')" 20000M \
      "$(dep "t434_xa_gwmerge_$V${GW_SUFFIX:-}")" "$JB" board "$KIT" gwboard "'$A'" ;;
  collect)
    V=${VARIANT:?VARIANT}
    N="${CONTROL_NAME-ridge_0.25}"; for w in ${WEIGHTS:-0.25 0}; do N="$N attn_${V}_$w"; done
    submit "t434_xa_collect_$V$SX" - 1 2 1:00:00 8000M "$(dep "t434_xa_board_$V${BOARD_SUFFIX:-}" | sed 's/afterok/afterany/')" \
      "$JB" collect "$KIT" gwboard "'$N'" "$W/entry_v2" ;;
  *) die "usage: submit_xcell_attn.sh push|fit|score|split|gw|board|collect" ;;
esac
