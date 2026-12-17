#!/bin/bash
# t434 C22 submitter: recipe v1 on the genome-wide EIC validation board (Fir). Runs on the laptop;
# called by cruxvault/results/t434/valboard/runall.sh, which decides when each stage is due.
#
#   bash slurm/t434/submit_valboard.sh probe
#       core probe: seed 0, target 0 (C02M22), every chromosome (the pilot chromosomes are already
#       in the file and are kept), kit T434C8 (the kit of the pilot cores); a 25-min progress check
#   bash slurm/t434/submit_valboard.sh cores        (stage A, after the probe)
#         cores    seed 0 tasks 1-42, then seed 1 tasks 0-42 (afterany on seed 0), then seed 2
#                  (afterany on seed 1): one seed array at a time, %12, so at most 12 torch
#                  imports run at once (Fir fails above ~12); every chromosome; kit T434C8
#         mean     `core mean --rule arithmetic` genome-wide (afterany on seed 2)
#   bash slurm/t434/submit_valboard.sh board        (stage B, after the mean has finished)
#         fusion   slurm/t434/fusion_job.sh genome-wide, 43 tasks, %12, on a view of the store
#                  that holds only ens_arithmetic; fused store $W/cores_late
#         entry    valboard_job.sh entry, 45 tasks, %12 (afterany on the fusion array)
#         collect  valboard_job.sh collect (afterany on the entry array)
#   Each array gets a 25-min progress check of its first task. Time limits come from plan.tsv
#   (runall.sh writes them from the probe).
#
# Every sbatch: name refused if already in valboard/JOBS.tsv; `tools.t434.budget gate --add <cap>`
# first, with cap = tasks x CPUs x time limit (the worst case: a hang cannot spend more than the
# gate reserved); --account=def-maxwl --gres=none --export=ALL, the bad-node exclude list of
# arms/fork13/runall.sh, <= 4000 MB per CPU. Not slurm/t434/submit_core.sh: it has no --exclude
# and submits a geometric mean this board does not use (valboard/DECISIONS.md).
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
D=$REPO/cruxvault/results/t434/valboard
LEDGER=$D/JOBS.tsv
H=fir
O=/project/def-maxwl/mforooz/ONION
KITS=/project/def-maxwl/mforooz/onion_kit
KIT_CORE=$KITS/T434C8
KITID=${KITID:-T434C22b}   # retry 1 (T434C22 holds the first job bodies; unused)
KIT=$KITS/$KITID
RUN=base_mm_nd_trainonly
RUNDIR=$O/runs_t434/$RUN
STORE=/scratch/mforooz/t434/cores
W=/scratch/mforooz/t434/valboard
VIEW=$W/store_view
FUSED=$W/cores_late
ENTRY=${ENTRY_DIR:-$W/entry_v1}
TABLES=$O/tables/eic_v1_3
EV=$O/eval/eic_v1_3/evalset.json
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
die() { echo "submit_valboard: $*" >&2; exit 2; }

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobid() { [ -f "$LEDGER" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' "$LEDGER" | tail -1 || true; }
record() {  # name job_id array cpus time cap
  [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$H" "$2" "$3" "$4" "$5" "$6" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
}
# worst-case CPU-h of one submission: tasks x CPUs x time limit (array "a-b%n", "k" or "-")
worst() {
  awk -v arr="$1" -v c="$2" -v t="$3" 'BEGIN{
    n = 1; s = arr; sub(/%.*/, "", s)
    if (s ~ /-/) { split(s, q, "-"); n = q[2] - q[1] + 1 }
    k = split(t, p, ":"); h = (k == 3) ? p[1] + p[2] / 60 + p[3] / 3600 : p[1] / 60 + p[2] / 3600
    x = n * c * h; printf "%d", (x == int(x)) ? x : int(x) + 1 }'
}
submit() {  # name array cpus mem time env script [extra sbatch args] -- job args
  local name=$1 arr=$2 cpus=$3 mem=$4 tl=$5 envs=$6 script=$7; shift 7
  local extra=()
  while [ $# -gt 0 ] && [ "$1" != -- ]; do extra+=("$1"); shift; done
  shift
  [ -z "$(jobid "$name")" ] || die "refused: $name is already in $LEDGER"
  local mb=${mem%M}
  [[ "$mb" =~ ^[0-9]+$ ]] && [ "$mb" -le $((cpus * 4000)) ] || die "$name: MEM $mem > 4000M x $cpus CPUs"
  local cap; cap=$(worst "$arr" "$cpus" "$tl")
  local a="" out="$W/logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$W/logs/%x_%A_%a.out"; }
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$cap") >&2 \
    || die "budget gate refused $name (+$cap CPU-h); nothing more submitted"
  local j
  j=$(remote "mkdir -p $W/logs && $envs sbatch --parsable --account=def-maxwl --gres=none --export=ALL \
--exclude=$EXCL --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl ${extra[*]:-} \
--output=$out $script $*")
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || die "sbatch gave no job id for $name: $j"
  record "$name" "$j" "$arr" "$cpus" "$tl" "$cap"
  echo "$name $j"
}
plan() { awk -F'\t' -v k="$1" '$1==k{print $2}' "$D/plan.tsv"; }
need() { local v; v=$(plan "$1"); [ -n "$v" ] || die "plan.tsv has no $1"; echo "$v"; }
VB=$KIT/cruxvault/results/t434/valboard/valboard_job.sh
CJ=$KIT_CORE/slurm/t434/core_job.sh

case "${1:-}" in
  probe)
    # recorded before this retry with the cap 16 (= 1 x 2 CPUs x 8 h, the same rule)
    remote "mkdir -p $W/logs" >/dev/null
    rsync -a -e 'ssh -o BatchMode=yes' "$D/targets.tsv" "$D/entry.tsv" "$H:$W/"
    submit t434_vb_core_s0_probe 0 2 8000M 8:00:00 "" "$CJ" -- \
      predict "$KIT_CORE" "$RUNDIR/seed0" val all "$W/targets.tsv" "$STORE" "$TABLES" "$EV"
    p=$(jobid t434_vb_core_s0_probe)
    submit t434_vb_progress_core_probe - 1 1000M 0:40:00 "" "$CJ" \
      --dependency=after:${p}_0 -- progress "$W/logs/t434_vb_core_s0_probe_${p}_0.out" ;;
  cores)
    CT=$(need core_time); CM=$(need core_mem); CC=$(need core_cpus); MT=$(need mean_time)
    rsync -a -e 'ssh -o BatchMode=yes' "$D/targets.tsv" "$D/entry.tsv" "$H:$W/"
    dep=""
    for s in 0 1 2; do
      arr=0-42%12; [ "$s" = 0 ] && arr=1-42%12
      submit t434_vb_core_s$s "$arr" "$CC" "$CM" "$CT" "" "$CJ" ${dep:+--dependency=afterany:$dep} -- \
        predict "$KIT_CORE" "$RUNDIR/seed$s" val all "$W/targets.tsv" "$STORE" "$TABLES" "$EV"
      dep=$(jobid t434_vb_core_s$s)
    done
    s0=$(jobid t434_vb_core_s0)
    submit t434_vb_progress_core - 1 1000M 0:40:00 "" "$CJ" \
      --dependency=after:${s0}_1 -- progress "$W/logs/t434_vb_core_s0_${s0}_1.out"
    submit t434_vb_coremean - 2 8000M "$MT" "" "$CJ" \
      --dependency=afterany:$dep -- mean "$KIT_CORE" "$STORE" "$RUN" 0,1,2 val arithmetic ;;
  board)
    FT=$(need fusion_time); ET=$(need entry_time)
    rsync -a -e 'ssh -o BatchMode=yes' "$D/targets.tsv" "$D/entry.tsv" "$H:$W/"
    # the fusion reads only the arithmetic ensemble: a store view with that one source
    remote "mkdir -p $VIEW/$RUN && ln -sfn $STORE/$RUN/ens_arithmetic $VIEW/$RUN/ens_arithmetic" >/dev/null
    submit t434_vb_fusion 0-42%12 6 24000M "$FT" "KIT=$KIT FUSED=$FUSED" \
      "$KIT/slurm/t434/fusion_job.sh" -- "$VIEW" "$RUN" val all "$W/targets.tsv"
    f=$(jobid t434_vb_fusion)
    submit t434_vb_progress_fusion - 1 1000M 0:40:00 "" "$VB" \
      --dependency=after:${f}_0 -- progress "$W/logs/t434_vb_fusion_${f}_0.out" "kept inputs" 1
    submit t434_vb_entry 0-44%12 5 20000M "$ET" "" "$VB" --dependency=afterany:$f -- entry "$KIT" "$ENTRY"
    e=$(jobid t434_vb_entry)
    submit t434_vb_progress_entry - 1 1000M 0:40:00 "" "$VB" \
      --dependency=after:${e}_0 -- progress "$W/logs/t434_vb_entry_${e}_0.out" "valboard entry job" 1
    submit t434_vb_collect - 2 8000M 0:30:00 "" "$VB" --dependency=afterany:$e -- collect "$KIT" "$ENTRY" ;;
  board_retry)
    # The first board run (entry array 11294696, entry_v1) scored 36 of 45 and its collect died.
    # Three separate defects, all in tools/t434/recipe.py, all fixed on this branch:
    #   7 model tasks  the target's row is native-layer or a single replicate, which
    #                  validation_rows skipped; now read by measurement id (target_row_by_id)
    #   2 average      killed at 20000M; they get 12 CPUs and 48000M here
    #   all 36 scored  their raw json carried no lambda_source, which the frozen scorer's collect
    #                  reads, so collect raised KeyError and would have failed at 45 of 45 too
    # Because the last defect is in every raw json already written, this rerun writes a FRESH
    # entry folder (ENTRY_DIR) rather than reusing entry_v1: the job skips a track whose score
    # already exists, so reusing it would keep the json files that cannot be collected. entry_v1
    # is left untouched as the record of the first run. KITID must name a kit built from this
    # branch; the fixes are not in T434C22b.
    [ -n "${KITID:-}" ] && [ "$KITID" != T434C22b ] || die "board_retry needs KITID=<a kit built from this branch>"
    [ -n "${ENTRY_DIR:-}" ] || die "board_retry needs ENTRY_DIR=<a fresh entry folder>, not entry_v1"
    ET=$(need entry_time)
    rsync -a -e 'ssh -o BatchMode=yes' "$D/targets.tsv" "$D/entry.tsv" "$H:$W/"
    submit t434_vb_entry_retry1 0-42%12 5 20000M "$ET" "" "$VB" -- entry "$KIT" "$ENTRY"
    submit t434_vb_entry_avg_retry1 43-44 12 48000M 2:00:00 "" "$VB" -- entry "$KIT" "$ENTRY"
    e1=$(jobid t434_vb_entry_retry1); e2=$(jobid t434_vb_entry_avg_retry1)
    submit t434_vb_progress_entry_retry1 - 1 1000M 0:40:00 "" "$VB" \
      --dependency=after:${e1}_0 -- progress "$W/logs/t434_vb_entry_retry1_${e1}_0.out" "valboard entry job" 1
    submit t434_vb_collect_retry1 - 2 8000M 0:30:00 "" "$VB" \
      --dependency=afterany:$e1:$e2 -- collect "$KIT" "$ENTRY" ;;
  board_average)
    # The 2 Average fills (C34M02, C50M02) alone, then a fresh collect. They are the round-1
    # Average baseline of the DNase tracks, not model output, so they cannot be taken from
    # another entry: score_entry.cmd_average builds them from the 34 training bigWigs of that
    # assay. It holds all 34 genome-wide at float64 (~1 GB each), then a second blacklisted
    # copy, so the peak is near 100 GB. 20000M and 48000M were both killed. Fir's base nodes
    # are 192 CPUs and 768000M, exactly the 4000M per CPU this script enforces, so the memory
    # has to be bought with CPUs. Size it with AVG_MEM and AVG_CPUS, keeping that ratio.
    # NAME_SUFFIX keeps a later attempt out of the ledger's way.
    [ -n "${ENTRY_DIR:-}" ] || die "board_average needs ENTRY_DIR=<the entry folder to fill>"
    [ -n "${KITID:-}" ] && [ "$KITID" != T434C22b ] || die "board_average needs KITID=<a kit built from this branch>"
    AC=${AVG_CPUS:-40}; AM=${AVG_MEM:-160000M}; AT=${AVG_TIME:-3:00:00}; SX=${NAME_SUFFIX:-}
    submit "t434_vb_entry_avg$SX" 43-44 "$AC" "$AM" "$AT" "" "$VB" -- entry "$KIT" "$ENTRY"
    e=$(jobid "t434_vb_entry_avg$SX")
    submit "t434_vb_collect_avg$SX" - 2 8000M 0:30:00 "" "$VB" \
      --dependency=afterany:$e -- collect "$KIT" "$ENTRY" ;;
  *) die "usage: submit_valboard.sh probe|cores|board|board_retry|board_average" ;;
esac
