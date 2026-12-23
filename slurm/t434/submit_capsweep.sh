#!/bin/bash
# t434 ceiling sweep on the genome-wide EIC validation board (Fir). Runs on the laptop.
#
#   KITID=<kit> bash slurm/t434/submit_capsweep.sh sweep      43 model rows x 10 ceilings
#   KITID=<kit> bash slurm/t434/submit_capsweep.sh collect    the board of each ceiling (after sweep)
#   KITID=<kit> NAME=<fresh name> CHOICE=<choice.tsv> bash slurm/t434/submit_capsweep.sh compose
#   DRY_RUN=1 ...   print the sbatch lines, submit nothing
#
# The sweep reads the kept fused store /scratch/mforooz/t434/valboard/cores_late and never
# writes to it. A gate request is tasks x CPUs x the time limit. A name already in
# cruxvault/results/t434/capsweep/JOBS.tsv is refused. ssh exit 69 or 255: run `hpc up fir`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
[ -n "${KITID:-}" ] || { echo "submit_capsweep: needs KITID=<a kit built from this branch>" >&2; exit 2; }
KIT=/project/def-maxwl/mforooz/onion_kit/$KITID
W=/scratch/mforooz/t434/valboard
SW=${SWEEP_DIR:-/scratch/mforooz/t434/capsweep}
FILL=$W/entry_v2
D=$REPO/cruxvault/results/t434/capsweep
JOBS=$D/JOBS.tsv
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
PY=(env PYTHONPATH="$REPO/src:$REPO" /Users/mforooz/miniforge3/envs/candii/bin/python)
DRY=${DRY_RUN:-0}
die() { echo "submit_capsweep: $*" >&2; exit 2; }
remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
recorded() { [ -f "$JOBS" ] && awk -F'\t' -v n="$1" 'NR>1 && $1==n{print $3}' "$JOBS" | tail -1 || true; }
worst() {
  awk -v arr="$1" -v c="$2" -v t="$3" 'BEGIN{
    n = 1; s = arr; sub(/%.*/, "", s)
    if (s ~ /-/ && s != "-") { split(s, q, "-"); n = q[2] - q[1] + 1 }
    k = split(t, p, ":"); h = (k == 3) ? p[1] + p[2] / 60 + p[3] / 3600 : p[1] / 60 + p[2] / 3600
    x = n * c * h; printf "%d", (x == int(x)) ? x : int(x) + 1 }'
}
submit() {  # submit <name> <array|-> <cpus> <time> <mem> <extra sbatch> -- <command...>
  local name=$1 arr=$2 cpus=$3 tl=$4 mem=$5 extra=$6; shift 6; shift
  [ -z "$(recorded "$name")" ] || die "refused: $name is already in $JOBS"
  local mb=${mem%M}
  [ "$mb" -le $((cpus * 4000)) ] || die "$name: mem $mem above 4000M x $cpus CPUs"
  local cap; cap=$(worst "$arr" "$cpus" "$tl")
  local a="" out="$SW/logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$SW/logs/%x_%A_%a.out"; }
  local line="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL \
--job-name=$name $a --cpus-per-task=$cpus --time=$tl --mem=$mem $extra --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY budget gate --add $cap; $line"; return; fi
  (cd "$REPO" && "${PY[@]}" -m tools.t434.budget gate --add "$cap") \
    || die "budget gate refused $name (+$cap CPU-h); nothing more submitted"
  local id
  id=$(remote "mkdir -p $SW/logs && ${ENVS:-}$line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "$name: sbatch gave '$id'"
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "$arr" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id"
}
JB=$KIT/slurm/t434/capsweep_job.sh
if [ "$DRY" != 1 ]; then
  remote "test -e $JB" || die "kit $KIT has no capsweep_job.sh (run tools/onion_kit/push_kit.sh $KITID)"
  remote "test -d $W/cores_late/base_mm_nd_trainonly && test -s $FILL/scores/validation_C34M02.tsv" \
    || die "the fused store or the Average fills are missing on Fir"
fi
SX=${NAME_SUFFIX:-}
# SWEEP_KIND=rho SWEEP_VALUES="0.5 0.7 ..." sweeps the shrinkage instead (values hold no comma)
ENVS=""; [ -z "${SWEEP_KIND:-}" ] || ENVS="export SWEEP_KIND=$SWEEP_KIND SWEEP_VALUES='${SWEEP_VALUES:?}' && "
case "${1:-}" in
  sweep)
    submit "t434_cs_sweep$SX" "${ARRAY:-0-42%12}" 5 "${SWEEP_TIME:-1:30:00}" 20000M "" -- "$JB" sweep "$KIT" "$SW" ;;
  collect)
    e=$(recorded "t434_cs_sweep$SX"); [ -n "$e" ] || die "the sweep array is not recorded yet"
    submit "t434_cs_collect$SX${COLLECT_SUFFIX:-}" - 2 2:00:00 8000M "--dependency=afterany:$e" -- "$JB" collect "$KIT" "$SW" "$FILL" ;;
  compose)
    [ -n "${NAME:-}" ] && [ -s "${CHOICE:-}" ] || die "compose needs NAME=<fresh name> CHOICE=<choice.tsv>"
    remote "mkdir -p $SW/choices"
    rsync -a -e 'ssh -o BatchMode=yes' "$CHOICE" "$H:$SW/choices/$NAME.tsv"
    submit "t434_cs_compose_$NAME" - 2 0:30:00 8000M "" -- "$JB" compose "$KIT" "$SW" "$FILL" "$NAME" "$SW/choices/$NAME.tsv" ;;
  *) die "usage: submit_capsweep.sh sweep|collect|compose" ;;
esac
