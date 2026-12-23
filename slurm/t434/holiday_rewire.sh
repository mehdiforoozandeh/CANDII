#!/bin/bash
# t434 holiday, 2026-12-23: replace the second-pass ARRAYS of one variant by sweeper jobs
# (slurm/t434/holiday_sweep.sh), because Fir's per-user limit of about 5,000 queued tasks was hit.
#   holiday_rewire.sh <variant> <seeds csv>          DRY_RUN=1 prints the steps only
# Per array X (core_<V>_s<k>_p2; then blend_<V>_c2 and entries_<V>_c2 together):
#   1 every dependent gets a list in which X is replaced by a job that stays pending (X's own
#     predecessor), so no dependent is ever without a dependency;  2 scancel X (that id only);
#   3 submit the sweeper Y with X's old dependency;  4 the dependents get Y in place of the stand-in.
# Ledgers: Y is appended to JOBS.tsv and CHAIN.tsv; X's CHAIN.tsv purpose is marked CANCELLED.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
V=${1:?variant}; SEEDS=${2:?seeds}
H=/scratch/mforooz/t434/holiday; KIT=$H/kit; SW=$KIT/slurm/t434/holiday_sweep.sh
D=$REPO/cruxvault/results/t434/holiday; L=$D/JOBS.tsv; CH=$D/CHAIN.tsv
EX=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30343,fc30308,fc30603,fc30567,fc30607,fc30556,fc30557,fc30213,fc20605,fc20616
SB="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EX --open-mode=append"
DRY=${DRY_RUN:-0}
die() { echo "holiday_rewire: $*" >&2; exit 2; }
jid() { awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' "$L" | tail -1; }
r() { if [ "$DRY" = 1 ]; then echo "DRY remote: $1" >&2; else ssh -o BatchMode=yes fir "$1" </dev/null 2>/dev/null; fi; }
live() { [ "$DRY" = 1 ] && return 0; [ "$(ssh -o BatchMode=yes fir "squeue -h -j $1 -o %T" </dev/null 2>/dev/null | sort -u | tr -d '\n')" = PENDING ] || die "job $1 is not PENDING (all tasks): left as it is"; }
cmdof() { r "scontrol show job $1 | sed -n 's/^ *Command=//p' | head -1"; }
envof() { :; }
# sub <name> <cpus> <time> <mem> <dependency> <kill 0|1> <log> <env|-> <purpose> <command>
sub() {
  local name=$1 cpus=$2 tl=$3 mem=$4 dep=$5 kill=$6 log=$7 envs=$8 why=$9 cmd=${10}
  [ -z "$(jid "$name")" ] || die "$name is already in the ledger"
  local cap; cap=$(awk -v c="$cpus" -v t="$tl" 'BEGIN{split(t,p,":"); printf "%d", c*p[1]}')
  local e=""; [ "$envs" = - ] || e="export $envs && "
  local k=""; [ "$kill" = 1 ] && k="--kill-on-invalid-dep=yes"
  local line="${e}$SB --job-name=$name --cpus-per-task=$cpus --mem=$mem --time=$tl --dependency=$dep $k --output=$log $cmd"
  if [ "$DRY" = 1 ]; then echo "DRY +$cap: $line" >&2; echo "DRY_$name"; return 0; fi
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$cap") >&2 || die "budget gate refused $name"
  local id; id=$(ssh -o BatchMode=yes fir "$line" </dev/null 2>/dev/null | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "sbatch gave no id for $name: '$id' (STOP: a dependent holds a stand-in dependency; fix by hand)"
  printf '%s\tfir\t%s\t\t%s\t%s\t%s\t%s\n' "$name" "$id" "$cpus" "$tl" "$cap" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$L"
  printf '%s\t%s\t%s\t%s\n' "$name" "$id" "$dep" "$why" >> "$CH"
  echo "$name: $id (+$cap)" >&2; echo "$id"
}
mark() {  # mark <old name> <old id> <new name> <new id>: CHAIN.tsv purpose of the cancelled array
  [ "$DRY" = 1 ] && return 0
  "$PY" - "$CH" "$1" "$3" "$4" <<'PY'
import sys
p, old, new, nid = sys.argv[1:5]
rows = [l.split("\t") for l in open(p).read().splitlines()]
for f in rows:
    if f[0] == old and "CANCELLED" not in f[3]:
        f[3] = f"CANCELLED 2026-12-23 (task limit), replaced by {new} {nid}; was: " + f[3]
open(p, "w").write("\n".join("\t".join(f) for f in rows) + "\n")
PY
}
r "test -s $SW" || [ "$DRY" = 1 ] || die "$SW is not in the kit"
NS=$(echo "$SEEDS" | tr ',' '\n' | wc -l | tr -d ' ')

# ---- cores: one sweeper per seed; the dependent is mean_<V> ---------------------------------------
MEAN=$(jid t434_h_mean_$V); live "$MEAN"
LIST=""; for k in ${SEEDS//,/ }; do LIST="$LIST:$(jid t434_h_core_${V}_s${k}_p2)"; done   # mean's list today
for k in ${SEEDS//,/ }; do
  X=$(jid t434_h_core_${V}_s${k}_p2); C1=$(jid t434_h_core_${V}_s$k); live "$X"; live "$C1"
  CMD=$(cmdof "$X"); ARGS=$(r "scontrol show job $X | grep -c ." >/dev/null; echo)
  RUN=$H/runs/${V}_trainonly/seed$k
  BODY="$KIT/slurm/t434/finalboard_job.sh core $KIT $RUN /scratch/mforooz/t434/final/board/targets.tsv $H/cores /scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34 /scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json"
  STAND=${LIST//:$X/:$C1}
  r "scontrol update JobId=$MEAN Dependency=afterany$STAND"
  r "scancel $X"
  Y=$(sub t434_h_core_${V}_s${k}_sw 3 72:00:00 12000M "afterany:$C1" 0 "$H/logs/core_${V}_s$k.out" - \
      "second pass of the cores of $V seed $k as ONE job over the 45 tracks (adds only missing chromosomes); replaces array $X" "$SW 0 44 $BODY")
  LIST=${LIST//:$X/:$Y}
  r "scontrol update JobId=$MEAN Dependency=afterany$LIST"
  mark t434_h_core_${V}_s${k}_p2 "$X" t434_h_core_${V}_s${k}_sw "$Y"
done

# ---- second chain: blend_c2 and entries_c2 -> two sweepers; the dependent is collect_<V>_c2 --------
B=$H/board/$V; RN=${V}_trainonly; T=/scratch/mforooz/t434/final/board/targets.tsv
TABLES=/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34
CO=$(jid t434_h_collect_$V); CO2=$(jid t434_h_collect_${V}_c2); BL2=$(jid t434_h_blend_${V}_c2); EN2=$(jid t434_h_entries_${V}_c2)
live "$CO"; live "$CO2"; live "$BL2"; live "$EN2"
SRCS=""; for k in ${SEEDS//,/ }; do SRCS="$SRCS,seed$k"; done; SRCS="${SRCS#,},ens_arithmetic"
RECIPE_SHA=$(shasum -a 256 "$REPO/cruxvault/results/t434/recipe/recipe_v2.json" | cut -d' ' -f1)
WEIGHT=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["cross_cell"]["weight"])' "$REPO/cruxvault/results/t434/recipe/recipe_v2.json")
BH=$((24 * (NS > 2 ? 2 : 1))); EH=$((48 * (NS > 2 ? 3 : 2) / 2))
r "scontrol update JobId=$CO2 Dependency=afterany:$CO"
r "scancel $EN2"; r "scancel $BL2"
YB=$(sub t434_h_blend_${V}_sw 4 $BH:00:00 16000M "afternotok:$CO" 1 "$H/logs/board_$V.out" \
     "STEPS=blend KIT=$KIT FUSED=$B/fused WEIGHT=$WEIGHT TABLES=$TABLES AVERAGE=/scratch/mforooz/t434_rebuild_v2/aux/eic_v1_7_acc34of34_average.h5" \
     "second chain, only if the collect failed: blend as ONE job over the 45 tracks; replaces array $BL2" \
     "$SW 0 44 $KIT/slurm/t434/fusion_job.sh $H/cores $RN val all $T")
YE=$(sub t434_h_entries_${V}_sw 5 $EH:00:00 20000M "afterany:$YB" 0 "$H/logs/board_$V.out" "ENTRY_KEEP_RAW=0" \
     "second chain: entries as ONE job over the 45 tracks (a scored track is skipped); replaces array $EN2" \
     "$SW 0 44 $KIT/slurm/t434/finalboard_job.sh entries $KIT $B $SRCS $T $TABLES /scratch/mforooz/t434/final/avg_control_v17.h5 $RECIPE_SHA")
r "scontrol update JobId=$CO2 Dependency=afterany:$YE"
mark t434_h_blend_${V}_c2 "$BL2" t434_h_blend_${V}_sw "$YB"
mark t434_h_entries_${V}_c2 "$EN2" t434_h_entries_${V}_sw "$YE"
echo "rewire $V: done" >&2
