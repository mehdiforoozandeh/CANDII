#!/bin/bash
# t434 core submitter: the one submitter of core stores (plan interface I2; chunks C8, C19 to C23).
# Runs on the laptop from a checkout of the repository.
#
#   bash slurm/t434/submit_core.sh <run> <seeds> <split> <chroms> <cluster> <folder>
#
#   run      run name under /project/def-maxwl/mforooz/ONION/runs_t434 (e.g. base_mm_nd_trainonly),
#            or a path relative to /project/def-maxwl/mforooz/ONION when it holds a `/`
#            (e.g. runs_t408/rcp_combo_w2x_unet_ext_mm). The run dirs are <run>/seed<k>.
#   seeds    comma list, e.g. 0,1,2. One job array per seed, one task per target.
#   split    val | blind
#   chroms   comma list (chr1,chr8,chr21) or `all`
#   cluster  fir | nibi
#   folder   result folder under cruxvault/results/t434 (e.g. valpilot). It must hold targets.tsv
#            (header with a `track` column); the jobs are ledgered in its JOBS.tsv (plan I6).
#
# Every call: refuse a job name already in the ledger; for a blind split, refuse unless
# `python -m tools.t434.prereg gate --look $LOOK` exits 0 (LOOK and FREEZE must be set); then
# `python -m tools.t434.budget gate --add <cap>` before each sbatch (the budget STOP); sbatch over
# `ssh -o BatchMode=yes`; append a JOBS.tsv row; print `<name> <job id>`. With 2 or more seeds it
# then submits `core mean --rule arithmetic` and `--rule geometric` (afterany on the live arrays),
# and one 25-min progress check of the first array's task 0.
#
# Environment (defaults in brackets):
#   CAP_PER_SEED  CPU-h cap of one seed's array (required)
#   CPUS [8]  MEM [32000M]  TIME [3:00:00]  THROTTLE [12]  TASKS [0-<n targets - 1>]
#   KIT [T434C8] (a kit id under /project/def-maxwl/mforooz/onion_kit, pushed beforehand)
#   STORE [/scratch/mforooz/t434/cores]  TABLES [ONION/tables/eic_v1_3]
#   EVALSET [ONION/eval/eic_v1_3/evalset.json for val; required for blind]
#   LOOK, FREEZE (blind only)  NAME_SUFFIX (appended to job names)  NO_MEAN=1  NO_PROGRESS=1
#   CHECK_COUNTS, CHECK_OUT (passed to the job: the units check of core_job.sh)
#   STATS_TABLES (passed to the job: `core predict --stats-tables`, the class-typical C' source;
#                 unset = --tables, as before; C23, D29)
#   EXCLUDE      (a comma list of nodes: `sbatch --exclude` on every job; unset = no exclude)
#   DRY_RUN=1: run the blind refusal, print each sbatch command, and submit, gate and record
#              nothing.
# ssh exit 69 or 255: the tunnel is down; run `hpc up <cluster>`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
USAGE="usage: submit_core.sh <run> <seeds> <split> <chroms> <cluster> <folder>"
[ $# -eq 6 ] || { echo "$USAGE" >&2; exit 2; }
RUN=$1; SEEDS=$2; SPLIT=$3; CHROMS=$4; H=$5; FOLDER=$6
die() { echo "submit_core: $*" >&2; exit 2; }

[[ "$RUN" =~ ^[A-Za-z0-9._/-]+$ && "$RUN" != *..* && "$RUN" != /* ]] || die "bad run '$RUN'"
[[ "$SEEDS" =~ ^[0-9]+(,[0-9]+)*$ ]] || die "bad seeds '$SEEDS' (comma list of integers)"
case "$SPLIT" in val|blind) ;; *) die "split must be val or blind" ;; esac
[[ "$CHROMS" = all || "$CHROMS" =~ ^chr[0-9XY]+(,chr[0-9XY]+)*$ ]] || die "bad chroms '$CHROMS'"
case "$H" in fir|nibi) ;; *) die "cluster must be fir or nibi (Solar has other paths; not ported)" ;; esac
[[ "$FOLDER" =~ ^[A-Za-z0-9._/-]+$ && "$FOLDER" != *..* && "$FOLDER" != /* ]] || die "bad folder '$FOLDER'"
D="$REPO/cruxvault/results/t434/$FOLDER"
TG="$D/targets.tsv"
[ -s "$TG" ] || die "$TG is missing"
head -1 "$TG" | tr '\t' '\n' | grep -qx track || die "$TG has no \`track\` column"
NT=$(($(wc -l < "$TG") - 1))
[ "$NT" -ge 1 ] || die "$TG lists no target"
LEDGER="$D/JOBS.tsv"

O=/project/def-maxwl/mforooz/ONION
case "$RUN" in */*) RUNROOT="$O/$RUN" ;; *) RUNROOT="$O/runs_t434/$RUN" ;; esac
RNAME=$(basename "$RUNROOT")
KIT=/project/def-maxwl/mforooz/onion_kit/${KIT:-T434C8}
STORE=${STORE:-/scratch/mforooz/t434/cores}
TABLES=${TABLES:-$O/tables/eic_v1_3}
CPUS=${CPUS:-8}; MEM=${MEM:-32000M}; TL=${TIME:-3:00:00}; THR=${THROTTLE:-12}
TASKS=${TASKS:-0-$((NT - 1))}
SFX=${NAME_SUFFIX:+_$NAME_SUFFIX}
WORK=/scratch/mforooz/t434/$FOLDER
BL=()

# blind: every refusal before anything else (no gate, no ssh, no ledger row)
if [ "$SPLIT" = blind ]; then
  [ -n "${LOOK:-}" ] || die "blind split: set LOOK to a registered look (tools.t434.prereg register, push, then this)"
  [ -n "${FREEZE:-}" ] || die "blind split: set FREEZE to the blind freeze file"
  [ -n "${EVALSET:-}" ] || die "blind split: set EVALSET to the blind eval set"
  if [ -n "${DRY_RUN:-}" ]; then      # read-only twin of `prereg gate`: writes no gate_open_utc
    (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -c '
import sys
from pathlib import Path
from tools.t434 import prereg as PR
repo, look = Path(sys.argv[1]), sys.argv[2]
row = PR._row(PR.read_looks(repo), look)
if row is None or row["status"] not in ("registered", "submitted"):
    sys.exit(f"look {look} is not a registered look of {PR.LOOKS_REL}")
PR.resolve_commit(repo, row)' "$REPO" "$LOOK") >&2 || die "prereg gate refused look $LOOK; nothing submitted"
  else
    (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.prereg gate --look "$LOOK") >&2 \
      || die "prereg gate refused look $LOOK; nothing submitted"
  fi
  BL=("$FREEZE" "$LOOK")
fi
EV=${EVALSET:-$O/eval/eic_v1_3/evalset.json}
if [ -z "${DRY_RUN:-}" ]; then
  [ -n "${CAP_PER_SEED:-}" ] || die "set CAP_PER_SEED (CPU-h cap of one seed's array, from the probe)"
fi
CAP_PER_SEED=${CAP_PER_SEED:-0}
MEMMB=${MEM%M}
[[ "$MEMMB" =~ ^[0-9]+$ ]] && [ "$MEMMB" -le $((CPUS * 4000)) ] || die "MEM $MEM: want <= 4000M per CPU (${CPUS} CPUs)"

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
recorded() { [ -f "$LEDGER" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{f=1} END{exit !f}' "$LEDGER"; }
record() {  # name job_id array cpus time cap
  [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$H" "$2" "$3" "$4" "$5" "$6" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
}
ENVS="CHECK_COUNTS=${CHECK_COUNTS:-} CHECK_OUT=${CHECK_OUT:-}"
if [ -n "${STATS_TABLES:-}" ]; then
  [[ "$STATS_TABLES" =~ ^/[A-Za-z0-9._/-]+$ ]] || die "bad STATS_TABLES '$STATS_TABLES' (an absolute path)"
  ENVS="$ENVS STATS_TABLES=$STATS_TABLES"
fi
EXCL=""
if [ -n "${EXCLUDE:-}" ]; then
  [[ "$EXCLUDE" =~ ^[A-Za-z0-9]+(,[A-Za-z0-9]+)*$ ]] || die "bad EXCLUDE '$EXCLUDE' (comma list of nodes)"
  EXCL="--exclude=$EXCLUDE "
fi
submit() {  # name array cpus mem time cap [extra sbatch args] -- job args
  local name=$1 arr=$2 cpus=$3 mem=$4 tl=$5 cap=$6; shift 6
  local extra=()
  while [ $# -gt 0 ] && [ "$1" != -- ]; do extra+=("$1"); shift; done
  shift
  if recorded "$name"; then echo "refused: $name is already in $LEDGER" >&2; exit 1; fi
  local a="" out="$WORK/logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$WORK/logs/%x_%A_%a.out"; }
  local cmd="mkdir -p $WORK/logs && $ENVS sbatch --parsable --account=def-maxwl --gres=none --export=ALL \
${EXCL}--job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl ${extra[*]:-} --output=$out \
$KIT/slurm/t434/core_job.sh $*"
  if [ -n "${DRY_RUN:-}" ]; then
    echo "DRY_RUN gate --add $cap; ssh $H $cmd" >&2
    echo "$name DRYRUN_${name}"; return 0
  fi
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$cap") >&2 \
    || { echo "budget gate refused $name (+$cap CPU-h); nothing more submitted" >&2; exit 1; }
  local j
  j=$(remote "$cmd")
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$arr" "$cpus" "$tl" "$cap"
  echo "$name $j"
}

# the targets file travels with the jobs
if [ -z "${DRY_RUN:-}" ]; then
  remote "mkdir -p $WORK" >/dev/null
  rsync -a -e 'ssh -o BatchMode=yes' "$TG" "$H:$WORK/targets.tsv"
fi
IDS=(); FIRST=""; FIRSTNAME=""
for s in ${SEEDS//,/ }; do
  name="t434_core_${RNAME}_s${s}_${SPLIT}${SFX}"
  arr="$TASKS"; [[ "$arr" == *-* ]] && arr="$arr%$THR"
  line=$(submit "$name" "$arr" "$CPUS" "$MEM" "$TL" "$CAP_PER_SEED" -- predict "$KIT" \
    "$RUNROOT/seed$s" "$SPLIT" "$CHROMS" "$WORK/targets.tsv" "$STORE" "$TABLES" "$EV" ${BL[@]+"${BL[@]}"})
  echo "$line"
  j=${line##* }; IDS+=("$j")
  [ -n "$FIRST" ] || { FIRST=$j; FIRSTNAME=$name; }
done
NS=$(echo "$SEEDS" | tr ',' '\n' | wc -l | tr -d ' ')
if [ "$NS" -ge 2 ] && [ -z "${NO_MEAN:-}" ]; then
  dep=$(IFS=:; echo "${IDS[*]}")
  for rule in arithmetic geometric; do
    submit "t434_coremean_${RNAME}_${rule}_${SPLIT}${SFX}" - 2 8000M 1:00:00 2 \
      --dependency=afterany:$dep -- mean "$KIT" "$STORE" "$RNAME" "$SEEDS" "$SPLIT" "$rule"
  done
fi
if [ -z "${NO_PROGRESS:-}" ]; then
  t0=${TASKS%%[-,]*}
  submit "t434_coreprogress_${RNAME}_${SPLIT}${SFX}" - 1 1000M 0:40:00 1 \
    --dependency=after:${FIRST}_$t0 -- progress "$WORK/logs/${FIRSTNAME}_${FIRST}_$t0.out"
fi
