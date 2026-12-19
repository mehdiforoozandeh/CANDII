#!/bin/bash
# t434 C27: the no-ridge arm on the genome-wide validation board (Fir). Runs on the laptop.
#
#   bash slurm/t434/submit_valboard_noridge.sh entry     43 model rows, no fusion stage
#   bash slurm/t434/submit_valboard_noridge.sh collect    (after the entry array)
#   DRY_RUN=1 ...                                        print the sbatch lines, submit nothing
#
# PREREQUISITE: the genome-wide cores of stage A (`submit_valboard.sh cores`, through
# t434_vb_coremean). The arm needs NO fusion array -- that is the whole point of it -- so it does
# not wait on t434_vb_fusion and costs the board's stage B minus the fusion.
#
# A gate request is tasks x CPUs x the TIME LIMIT, never the expected cost: 45 x 5 x 0:45 = 169
# CPU-h for the entry array. Above the 100 CPU-h ask-first line, so a human submits this.
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir` and rerun.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/T434C27
W=/scratch/mforooz/t434/valboard
ENTRY=$W/entry_noridge
DEFAULT_ENTRY=$W/entry_v1
D=$REPO/cruxvault/results/t434/arms/fork8_noridge
VBD=$REPO/cruxvault/results/t434/valboard
JOBS=$D/JOBS.tsv
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
PY=(env PYTHONPATH="$REPO/src:$REPO" /Users/mforooz/miniforge3/envs/candii/bin/python)
DRY=${DRY_RUN:-0}
die() { echo "submit_valboard_noridge: $*" >&2; exit 2; }

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
recorded() { [ -f "$JOBS" ] && awk -F'\t' -v n="$1" 'NR>1 && $1==n{print $3}' "$JOBS" | tail -1 || true; }
# worst case of one submission: tasks x CPUs x time limit (array "a-b%n" or "-")
worst() {
  awk -v arr="$1" -v c="$2" -v t="$3" 'BEGIN{
    n = 1; s = arr; sub(/%.*/, "", s)
    if (s ~ /-/ && s != "-") { split(s, q, "-"); n = q[2] - q[1] + 1 }
    k = split(t, p, ":"); h = (k == 3) ? p[1] + p[2] / 60 + p[3] / 3600 : p[1] / 60 + p[2] / 3600
    x = n * c * h; printf "%d", (x == int(x)) ? x : int(x) + 1 }'
}
submit() {  # submit <name> <array|-> <cpus> <time> <mem> <extra sbatch> -- <command...>
  local name=$1 arr=$2 cpus=$3 tl=$4 mem=$5 extra=$6; shift 6; shift   # drop the --
  [ -z "$(recorded "$name")" ] || { echo "$name: recorded $(recorded "$name"), skip"; return; }
  local mb=${mem%M}
  [ "$mb" -le $((cpus * 4000)) ] || die "$name: mem $mem above 4000M x $cpus CPUs"
  local cap; cap=$(worst "$arr" "$cpus" "$tl")
  local a="" out="$W/logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$W/logs/%x_%A_%a.out"; }
  local line="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL \
--job-name=$name $a --cpus-per-task=$cpus --time=$tl --mem=$mem $extra --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY budget gate --add $cap; $line"; return; fi
  (cd "$REPO" && "${PY[@]}" -m tools.t434.budget gate --add "$cap") \
    || die "budget gate refused $name (+$cap CPU-h); nothing more submitted"
  local id
  id=$(remote "mkdir -p $W/logs && $line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "$name: sbatch gave '$id'"
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "$arr" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id"
}

[ "$DRY" = 1 ] || remote "test -e $KIT/slurm/t434/valboard_noridge_job.sh" \
  || die "kit $KIT is missing the job body (run tools/onion_kit/push_kit.sh T434C27)"
VB=$KIT/slurm/t434/valboard_noridge_job.sh

case "${1:-}" in
  entry)
    ET=$(awk -F'\t' '$1=="entry_time"{print $2}' "$VBD/plan.tsv")
    [ -n "$ET" ] || die "valboard/plan.tsv has no entry_time"
    [ "$DRY" = 1 ] || remote "test -d /scratch/mforooz/t434/cores" || die "stage A cores are missing"
    rsync -a -e 'ssh -o BatchMode=yes' "$VBD/targets.tsv" "$VBD/entry.tsv" "$H:$W/"
    # the array keeps the board's 0-44 task-id -> entry.tsv row mapping; the 2 Average rows exit 0
    submit t434_vbnr_entry 0-44%12 5 "$ET" 20000M "" -- "$VB" entry "$KIT" "$ENTRY" ;;
  collect)
    e=$(recorded t434_vbnr_entry)
    [ -n "$e" ] || die "the entry array is not recorded yet"
    submit t434_vbnr_collect - 2 0:30:00 8000M "--dependency=afterany:$e" -- \
      "$VB" collect "$KIT" "$ENTRY" "$DEFAULT_ENTRY" ;;
  *) die "usage: submit_valboard_noridge.sh entry|collect" ;;
esac
