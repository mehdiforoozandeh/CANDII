#!/bin/bash
# t434 C22 submitter: recipe v1 on the genome-wide EIC validation board (Fir). Runs on the laptop;
# called by cruxvault/results/t434/valboard/runall.sh, which decides when each stage is due.
#
#   bash slurm/t434/submit_valboard.sh probe
#       core probe: seed 0, target 0 (C02M22), every chromosome (the pilot chromosomes are already
#       in the file and are kept), kit T434C8 (the kit of the pilot cores); a 25-min progress check
#   bash slurm/t434/submit_valboard.sh chain
#       after the probe, as one dependency chain on live jobs:
#         cores    seed 0 tasks 1-42, seeds 1 and 2 tasks 0-42, every chromosome, %12 (kit T434C8)
#         mean     `core mean --rule arithmetic` genome-wide (afterany on the 3 core arrays)
#         fusion   slurm/t434/fusion_job.sh genome-wide, 43 tasks, %12 (afterok on the mean), on a
#                  view of the store that holds only ens_arithmetic; fused store $W/cores_late
#         entry    valboard_job.sh entry, 45 tasks, %12 (afterany on the fusion array)
#         collect  valboard_job.sh collect (afterany on the entry array)
#       plus a 25-min progress check of the first task of each array.
#       Reads plan.tsv (written by runall.sh from the probe) for the time limits and CPU-h caps.
#
# Every sbatch: name refused if already in valboard/JOBS.tsv; `tools.t434.budget gate --add <cap>`
# first; --account=def-maxwl --gres=none --export=ALL, the bad-node exclude list of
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
KIT=$KITS/T434C22
RUN=base_mm_nd_trainonly
RUNDIR=$O/runs_t434/$RUN
STORE=/scratch/mforooz/t434/cores
W=/scratch/mforooz/t434/valboard
VIEW=$W/store_view
FUSED=$W/cores_late
ENTRY=$W/entry_v1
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
submit() {  # name array cpus mem time cap env script [extra sbatch args] -- job args
  local name=$1 arr=$2 cpus=$3 mem=$4 tl=$5 cap=$6 envs=$7 script=$8; shift 8
  local extra=()
  while [ $# -gt 0 ] && [ "$1" != -- ]; do extra+=("$1"); shift; done
  shift
  [ -z "$(jobid "$name")" ] || die "refused: $name is already in $LEDGER"
  local mb=${mem%M}
  [[ "$mb" =~ ^[0-9]+$ ]] && [ "$mb" -le $((cpus * 4000)) ] || die "$name: MEM $mem > 4000M x $cpus CPUs"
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

case "${1:-}" in
  probe)
    remote "mkdir -p $W/logs" >/dev/null
    rsync -a -e 'ssh -o BatchMode=yes' "$D/targets.tsv" "$D/entry.tsv" "$H:$W/"
    submit t434_vb_core_s0_probe 0 2 8000M 8:00:00 16 "" "$KIT_CORE/slurm/t434/core_job.sh" -- \
      predict "$KIT_CORE" "$RUNDIR/seed0" val all "$W/targets.tsv" "$STORE" "$TABLES" "$EV"
    p=$(jobid t434_vb_core_s0_probe)
    submit t434_vb_progress_core_probe - 1 1000M 0:40:00 1 "" "$KIT_CORE/slurm/t434/core_job.sh" \
      --dependency=after:${p}_0 -- progress "$W/logs/t434_vb_core_s0_probe_${p}_0.out" ;;
  chain)
    [ -s "$D/plan.tsv" ] || die "plan.tsv is missing (runall.sh writes it from the probe)"
    CT=$(plan core_time); CC=$(plan core_cap_per_array)
    FT=$(plan fusion_time); FC=$(plan fusion_cap)
    ET=$(plan entry_time); EC=$(plan entry_cap)
    rsync -a -e 'ssh -o BatchMode=yes' "$D/targets.tsv" "$D/entry.tsv" "$H:$W/"
    # the fusion reads only the arithmetic ensemble: a store view with that one source
    remote "mkdir -p $VIEW/$RUN && ln -sfn $STORE/$RUN/ens_arithmetic $VIEW/$RUN/ens_arithmetic" >/dev/null
    submit t434_vb_core_s0 1-42%12 2 8000M "$CT" "$CC" "" "$KIT_CORE/slurm/t434/core_job.sh" -- \
      predict "$KIT_CORE" "$RUNDIR/seed0" val all "$W/targets.tsv" "$STORE" "$TABLES" "$EV"
    s0=$(jobid t434_vb_core_s0)
    submit t434_vb_core_s1 0-42%12 2 8000M "$CT" "$CC" "" "$KIT_CORE/slurm/t434/core_job.sh" -- \
      predict "$KIT_CORE" "$RUNDIR/seed1" val all "$W/targets.tsv" "$STORE" "$TABLES" "$EV"
    s1=$(jobid t434_vb_core_s1)
    submit t434_vb_core_s2 0-42%12 2 8000M "$CT" "$CC" "" "$KIT_CORE/slurm/t434/core_job.sh" -- \
      predict "$KIT_CORE" "$RUNDIR/seed2" val all "$W/targets.tsv" "$STORE" "$TABLES" "$EV"
    s2=$(jobid t434_vb_core_s2)
    submit t434_vb_progress_core - 1 1000M 0:40:00 1 "" "$KIT_CORE/slurm/t434/core_job.sh" \
      --dependency=after:${s1}_0 -- progress "$W/logs/t434_vb_core_s1_${s1}_0.out"
    submit t434_vb_coremean - 2 8000M 6:00:00 12 "" "$KIT_CORE/slurm/t434/core_job.sh" \
      --dependency=afterany:$s0:$s1:$s2 -- mean "$KIT_CORE" "$STORE" "$RUN" 0,1,2 val arithmetic
    m=$(jobid t434_vb_coremean)
    submit t434_vb_fusion 0-42%12 6 24000M "$FT" "$FC" "KIT=$KIT FUSED=$FUSED" \
      "$KIT/slurm/t434/fusion_job.sh" --dependency=afterok:$m -- "$VIEW" "$RUN" val all "$W/targets.tsv"
    f=$(jobid t434_vb_fusion)
    submit t434_vb_progress_fusion - 1 1000M 0:40:00 1 "" "$KIT/cruxvault/results/t434/valboard/valboard_job.sh" \
      --dependency=after:${f}_0 -- progress "$W/logs/t434_vb_fusion_${f}_0.out" "kept inputs" 1
    submit t434_vb_entry 0-44%12 6 24000M "$ET" "$EC" "" "$KIT/cruxvault/results/t434/valboard/valboard_job.sh" \
      --dependency=afterany:$f -- entry "$KIT" "$ENTRY"
    e=$(jobid t434_vb_entry)
    submit t434_vb_progress_entry - 1 1000M 0:40:00 1 "" "$KIT/cruxvault/results/t434/valboard/valboard_job.sh" \
      --dependency=after:${e}_0 -- progress "$W/logs/t434_vb_entry_${e}_0.out" "valboard entry job" 1
    submit t434_vb_collect - 2 8000M 1:00:00 2 "" "$KIT/cruxvault/results/t434/valboard/valboard_job.sh" \
      --dependency=afterany:$e -- collect "$KIT" "$ENTRY" ;;
  *) die "usage: submit_valboard.sh probe|chain" ;;
esac
