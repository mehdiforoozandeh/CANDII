#!/bin/bash
# t434 C13: ChromImpute on the ICC board (plan I9), the jobs before the rival store. CPU only. Runs
# on the laptop from any directory; called by cruxvault/results/t434/rivals/chromimpute/runall.sh,
# never by hand. Every call: refuse a name already in JOBS.tsv; `python -m tools.t434.budget gate
# --add <cap>` (the budget STOP); sbatch on Fir over `ssh -o BatchMode=yes`; one JOBS.tsv row (plan
# I6); print the job id. DRY_RUN=1 prints the remote command and submits nothing.
#
#   rival_chromimpute.sh probe
#       job t434_chromimpute_probe: competitors/chromimpute/icc/icc.py run --probe: the compendium
#       and the position-panel grid, Convert and ComputeGlobalDist for every mark, then
#       GenerateTrainData, Train, Apply and collect for ONE target (the target whose assay has the
#       most compendium tracks); writes $R/work/probe.json (seconds per stage, projected CPU-h of
#       the rest). 8 CPUs, 32000M, 3 h; ledger cap 24 (the limit).
#   rival_chromimpute.sh full <cpus> <hours> <cap> [full|full2]
#       job t434_chromimpute_<full|full2>: icc.py run on every target, resuming the work dir (every
#       finished item is skipped), then collect -> $R/pred/<target>.npz (the rival store's input).
#       <cpus> CPUs at 4000M each; one java process per CPU at -mx3000M. full2 is the resume after
#       a full job that ended TIMEOUT (runall.sh decides).
# The store and metric jobs are slurm/t434/rival_score.sh (store|metrics chromimpute), kit T434C13.
#
# Fir paths: R=/scratch/mforooz/t434/rivals/chromimpute/{work,pred,fit.json,store,score,logs}. Jar:
# /project/def-maxwl/mforooz/tools/ChromImpute.jar (v1.0.5, sha256 a5b9854b...); java 21.0.1 from
# CVMFS by absolute path (JAVA_TOOL_OPTIONS dropped: the module's -Xmx2g overrides -mx). Identity
# run: the t408 train-only seed 0 (as rival_score.sh; its checkpoint is never read). ssh exit 69 or
# 255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
# T434_RIVAL_* variables point this script at another table version (cruxvault/results/t434/final/
# RIVALS_REBUILD.md); the defaults are the eic_v1_3 board.
PFX=${T434_RIVAL_PREFIX:-t434_}
KIT=${T434_RIVAL_KITDIR:-/project/def-maxwl/mforooz/onion_kit/T434C13}
O=/project/def-maxwl/mforooz/ONION
EV=${T434_RIVAL_EV:-$O/eval/eic_v1_3/evalset.json}
RUN=${T434_RIVAL_RUN:-$O/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0}
JAR=/project/def-maxwl/mforooz/tools/ChromImpute.jar
JAVA=/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Core/java/21.0.1/bin/java
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --export=ALL --nice=100 --exclude=$EXCL"
R=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/chromimpute
LEDGER=$REPO/${T434_RIVAL_LEDGERS:-cruxvault/results/t434/rivals}/chromimpute/JOBS.tsv
ICC="$KIT/slurm/onion_kit/run.sh $KIT competitors/chromimpute/icc/icc.py run --run $RUN --evalset $EV \
--work $R/work --out $R/pred --jar $JAR --java $JAVA --mx 3000M"

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
recorded() { [ -f "$LEDGER" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{f=1} END{exit !f}' "$LEDGER"; }
gate() { (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$1") >&2; }
record() {  # name job_id cpus time cap
  mkdir -p "$(dirname "$LEDGER")"
  [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf '%s\tfir\t%s\t\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
}
submit() {  # name cpus mem time cap sbatch-tail
  local name=$1 cpus=$2 mem=$3 tl=$4 cap=$5 tail=$6
  if recorded "$name"; then echo "refused: $name is already in $LEDGER" >&2; exit 1; fi
  local cmd="mkdir -p $R/logs && export OMP_NUM_THREADS=1 && \
sbatch --parsable $SB --job-name=$name --cpus-per-task=$cpus --mem=$mem --time=$tl \
--output=$R/logs/%x_%j.out $tail"
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "$cmd" >&2; echo "DRY_$name"; return; fi
  gate "$cap" || { echo "budget gate refused $name (+$cap CPU-h)" >&2; exit 1; }
  local j
  j=$(remote "$cmd")
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$cpus" "$tl" "$cap"
  echo "$j"
}

MODE=${1:?usage: rival_chromimpute.sh probe|full ...}
shift
case "$MODE" in
  probe)
    submit ${PFX}chromimpute_probe 8 32000M 3:00:00 24 "$ICC --workers 8 --probe" ;;
  full)
    CPUS=${1:?cpus}; HRS=${2:?hours}; CAP=${3:?cap}; NM=${4:-full}
    case "$NM" in full|full2) ;; *) echo "name must be full or full2" >&2; exit 2 ;; esac
    [[ "$CPUS" =~ ^[0-9]+$ && "$HRS" =~ ^[0-9]+$ && "$CAP" =~ ^[0-9]+$ ]] || { echo "cpus, hours, cap: integers" >&2; exit 2; }
    submit "${PFX}chromimpute_$NM" "$CPUS" "$((CPUS * 4000))M" "$HRS:00:00" "$CAP" "$ICC --workers $CPUS" ;;
  *) echo "mode must be probe or full" >&2; exit 2 ;;
esac
