#!/bin/bash
# t434 C27: the validation board's stage B FUSION ARRAY ALONE (Fir). Runs on the laptop.
#
# WHY THIS EXISTS. `submit_valboard.sh board` submits five jobs in one case and cannot stop after
# the fusion: t434_vb_fusion, t434_vb_progress_fusion, t434_vb_entry (0-44%12, 169 CPU-h),
# t434_vb_progress_entry and t434_vb_collect. The entry and collect are deferred (coordinator,
# 2026-12-16: the publication number does not gate the blend decision), and the genome-wide ridge
# the fusion builds is needed either way -- by the imputation board's blend arm and by the
# deferred entry. So this script submits the first two of those five and nothing else.
#
#   bash slurm/t434/submit_valboard_fusion.sh          submit
#   DRY_RUN=1 ...                                      print the sbatch lines, submit nothing
#
# It mirrors `submit_valboard.sh board`'s fusion submission exactly -- same job name, array, CPUs,
# memory, time limit, environment, kit (T434C22b, the kit that board's plan.tsv was measured
# against, NOT this chunk's T434C27) and arguments -- and records the row in the valboard's own
# JOBS.tsv under the same name `t434_vb_fusion`. Recording it there is deliberate: that script
# refuses a name already in its ledger, so a later `submit_valboard.sh board` will skip the fusion
# it finds already submitted and go on to the entry. The ledger write is an append.
#
# Outputs: $FUSED/<run>/ens_arithmetic/val/<track>.h5 (the fused genome-wide cores) and the ridge
# at $FUSED/_ridge/<run>/val/pred/full/counts/<track>.h5 (fusion.py cmd_blend's default --ridge).
#
# A gate request is tasks x CPUs x the TIME LIMIT: 43 x 6 x 1:15:00 = 323, plus 1 for the progress
# check. ssh exit 69 or 255: the tunnel is down; run `hpc up fir` and rerun.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
D=$REPO/cruxvault/results/t434/valboard
LEDGER=$D/JOBS.tsv
H=fir
O=/project/def-maxwl/mforooz/ONION
KIT=/project/def-maxwl/mforooz/onion_kit/T434C22b
RUN=base_mm_nd_trainonly
STORE=/scratch/mforooz/t434/cores
W=/scratch/mforooz/t434/valboard
VIEW=$W/store_view
FUSED=$W/cores_late
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
DRY=${DRY_RUN:-0}
die() { echo "submit_valboard_fusion: $*" >&2; exit 2; }

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobid() { [ -f "$LEDGER" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' "$LEDGER" | tail -1 || true; }
record() {
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$H" "$2" "$3" "$4" "$5" "$6" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
}
worst() {  # tasks x CPUs x time limit; array "a-b%n" or "-"
  awk -v arr="$1" -v c="$2" -v t="$3" 'BEGIN{
    n = 1; s = arr; sub(/%.*/, "", s)
    if (s ~ /-/ && s != "-") { split(s, q, "-"); n = q[2] - q[1] + 1 }
    k = split(t, p, ":"); h = (k == 3) ? p[1] + p[2] / 60 + p[3] / 3600 : p[1] / 60 + p[2] / 3600
    x = n * c * h; printf "%d", (x == int(x)) ? x : int(x) + 1 }'
}
plan() { awk -F'\t' -v k="$1" '$1==k{print $2}' "$D/plan.tsv"; }

FT=$(plan fusion_time); [ -n "$FT" ] || die "valboard/plan.tsv has no fusion_time"
[ -z "$(jobid t434_vb_fusion)" ] || die "refused: t434_vb_fusion is already in $LEDGER as $(jobid t434_vb_fusion)"
[ "$DRY" = 1 ] || remote "test -s $STORE/$RUN/ens_arithmetic/val/C02M22.h5" \
  || die "stage A's genome-wide mean core is missing"

CAP_F=$(worst 0-42%12 6 "$FT"); CAP_P=$(worst - 1 0:40:00)
echo "fusion array: 43 tasks x 6 CPUs x $FT = $CAP_F CPU-h; progress $CAP_P"
if [ "$DRY" != 1 ]; then
  rsync -a -e 'ssh -o BatchMode=yes' "$D/targets.tsv" "$D/entry.tsv" "$H:$W/"
  # the fusion reads only the arithmetic ensemble: a store view with that one source
  remote "mkdir -p $VIEW/$RUN $W/logs && ln -sfn $STORE/$RUN/ens_arithmetic $VIEW/$RUN/ens_arithmetic" >/dev/null
fi

LINE_F="KIT=$KIT FUSED=$FUSED sbatch --parsable --account=def-maxwl --gres=none --export=ALL \
--exclude=$EXCL --job-name=t434_vb_fusion --array=0-42%12 --cpus-per-task=6 --mem=24000M \
--time=$FT --output=$W/logs/%x_%A_%a.out $KIT/slurm/t434/fusion_job.sh $VIEW $RUN val all $W/targets.tsv"
if [ "$DRY" = 1 ]; then echo "DRY gate --add $CAP_F; $LINE_F"; else
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$CAP_F") \
    || die "budget gate refused the fusion array (+$CAP_F CPU-h); nothing submitted"
  f=$(remote "$LINE_F" | tail -1 | cut -d';' -f1)
  [[ "$f" =~ ^[0-9]+$ ]] || die "sbatch gave no job id for t434_vb_fusion: $f"
  record t434_vb_fusion "$f" 0-42%12 6 "$FT" "$CAP_F"
  echo "t434_vb_fusion: $f"
  VB=$KIT/cruxvault/results/t434/valboard/valboard_job.sh
  LINE_P="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL \
--job-name=t434_vb_progress_fusion --cpus-per-task=1 --mem=1000M --time=0:40:00 \
--dependency=after:${f}_0 --output=$W/logs/%x_%j.out $VB progress $W/logs/t434_vb_fusion_${f}_0.out 'kept inputs' 1"
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$CAP_P") \
    || die "budget gate refused the progress check"
  p=$(remote "$LINE_P" | tail -1 | cut -d';' -f1)
  [[ "$p" =~ ^[0-9]+$ ]] || die "sbatch gave no job id for the progress check: $p"
  record t434_vb_progress_fusion "$p" - 1 0:40:00 "$CAP_P"
  echo "t434_vb_progress_fusion: $p"
fi
