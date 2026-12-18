#!/bin/bash
# t434 lead shrink-train: submitter (laptop). Every job is recorded in
# cruxvault/results/t434/leads/shrink-train/JOBS.tsv; a recorded name is refused; the sum of the
# reserved CPU-h (tasks x CPUs x time limit) may not pass CAP.
#   bash slurm/t434/submit_shrink_train.sh push
#   bash slurm/t434/submit_shrink_train.sh job <name> <array|-> <n tasks> <cpus> <h:mm:ss> <mem> <extra sbatch or ""> <job args...>
#   DRY_RUN=1 prints the sbatch line.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
X=/scratch/mforooz/t434/leads/shrink-train
D=$REPO/cruxvault/results/t434/leads/shrink-train
JOBS=$D/JOBS.tsv
CAP=145   # raised from 120 by the PI for the model-share fit, 2026-12-18
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
die() { echo "submit_shrink_train: $*" >&2; exit 2; }
remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then echo "ssh $H exited $rc: the tunnel is down." >&2; exit 69; fi
  return "$rc"
}
case "${1:-}" in
  push)
    remote "mkdir -p $X/code $X/logs $X/libs $X/fits"
    rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/t434/shrink_train.py" "$REPO/tools/t434/xcell_attn.py" \
      "$REPO/slurm/t434/shrink_train_job.sh" "$H:$X/code/"
    [ -d "$D/libs" ] && rsync -a -e 'ssh -o BatchMode=yes' "$D/libs/" "$H:$X/libs/"
    [ -d "$D/share_fit" ] && { remote "mkdir -p $X/share"; rsync -a -e 'ssh -o BatchMode=yes' "$D/share_fit/targets.tsv" "$H:$X/share/"; }
    [ -d "$D/fits" ] && rsync -a -e 'ssh -o BatchMode=yes' "$D/fits/" "$H:$X/fits/"
    remote "ls -l $X/code $X/libs $X/fits" ;;
  job)
    shift
    name=$1 arr=$2 n=$3 cpus=$4 tl=$5 mem=$6 extra=$7; shift 7
    [[ "$name" == t434_shrink-train_* ]] || die "job name must start with t434_shrink-train_"
    [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
    [ -z "$(awk -F'\t' -v n="$name" 'NR>1 && $1==n' "$JOBS")" ] || die "refused: $name is already in $JOBS"
    [ "${mem%M}" -le $((cpus * 4000)) ] || die "$name: mem $mem above 4000M x $cpus CPUs"
    cap=$(awk -v n="$n" -v c="$cpus" -v t="$tl" 'BEGIN{split(t, p, ":"); printf "%.2f", n * c * (p[1] + p[2] / 60 + p[3] / 3600)}')
    used=$(awk -F'\t' 'NR>1{s+=$7} END{printf "%.2f", s}' "$JOBS")
    awk -v u="$used" -v c="$cap" -v m="$CAP" 'BEGIN{exit !(u + c <= m)}' || die "$name: $used + $cap CPU-h passes the cap of $CAP"
    a=""; out="$X/logs/%x_%j.out"
    [ "$arr" != - ] && { a="--array=$arr"; out="$X/logs/%x_%A_%a.out"; }
    line="sbatch --parsable --account=def-maxwl --gres=none --exclude=$EXCL --job-name=$name $a --cpus-per-task=$cpus --time=$tl --mem=$mem $extra --output=$out $X/code/shrink_train_job.sh $*"
    if [ "${DRY_RUN:-0}" = 1 ]; then echo "DRY (+$cap CPU-h, total $used): $line"; exit 0; fi
    id=$(remote "mkdir -p $X/logs && $line" | tail -1 | cut -d';' -f1)
    [[ "$id" =~ ^[0-9]+$ ]] || die "$name: sbatch gave '$id'"
    printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "$arr" "$cpus" "$tl" "$cap" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
    echo "$name: $id (+$cap CPU-h, total $(awk -F'\t' 'NR>1{s+=$7} END{printf "%.2f", s}' "$JOBS"))" ;;
  *) die "usage: submit_shrink_train.sh push | job ..." ;;
esac
