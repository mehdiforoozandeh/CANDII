#!/bin/bash
# One Epi4D cluster job (t405, chunk C12). submit.py writes the sbatch lines; never run on a login
# node.
#
#   job.sh <kit> <config> prep  <measurement_id> <catalogue> [--oom-mem <MB>]
#   job.sh <kit> <config> count <measurement_id> <catalogue> [--gates]
#   job.sh <kit> <config> listdone <out file>        ids whose work/<id>/meta.json exists
#   job.sh <kit> <config> digest   <out file> <ids file>   rule 11 digest of every view h5
#   job.sh <kit> <config> collect  <out dir>          cost and step tables (epi4d collect)
#
# <kit> is <code>/<sha>, the tree push_kit.sh sent. Every path comes from <config>.
# Out of memory, prep only: when the build dies of memory (exit 137, or an oom_kill event in the
# job's cgroup), SLURM_RESTART_COUNT is 0 and the job asked for less than --oom-mem, the job
# submits a 1-CPU helper job (e4b_oomfix_<id>) and puts itself back in the queue on hold with
# `scontrol requeuehold`. The helper waits until the job is pending, raises its memory to --oom-mem
# with `scontrol update`, and releases it. The job keeps its id, so the afterok edges of the count
# jobs hold. If the cluster refuses any of this, the job ends failed and `submit.py retry-oom`
# resubmits it.
set -uo pipefail
KIT=${1:?usage: job.sh <kit> <config> <mode> ...}
CFG=${2:?config}
MODE=${3:?mode}
shift 3

# ---- config values (python3 of the node; conda is not active yet)
eval "$(python3 - "$CFG" <<'PY'
import json, shlex, sys
c = json.load(open(sys.argv[1]))
for k in ("root", "logs", "work", "conda_sh", "env_counts", "cluster"):
    print(f"E4_{k.upper()}={shlex.quote(str(c[k]))}")
print("E4_FLAGS=(" + " ".join(shlex.quote(x) for x in c["sbatch_flags"]) + ")")
PY
)" || { echo "job.sh: cannot read $CFG" >&2; exit 2; }

[ -f "$E4_ROOT/env/epi4d_env.sh" ] && { set +u; source "$E4_ROOT/env/epi4d_env.sh"; set -u; }
set +u; source "$E4_CONDA_SH" && conda activate "$E4_ENV_COUNTS"; rc=$?; set -u
[ $rc -eq 0 ] || { echo "job.sh: conda activate $E4_ENV_COUNTS failed" >&2; exit 2; }
export PYTHONPATH="$KIT/tools${PYTHONPATH:+:$PYTHONPATH}" PYTHONUNBUFFERED=1
JID=${SLURM_JOB_ID:-none}
echo "== e4b $MODE $* cluster=$E4_CLUSTER job=$JID restart=${SLURM_RESTART_COUNT:-0} host=$(hostname) $(date -u +%FT%TZ)"

# oom_kill events of this job's cgroup (v2 memory.events, v1 memory.oom_control); 0 if unknown
oom_events() {
  local p d n total=0
  p=$(awk -F: '$2=="" || $2 ~ /memory/ {print $3; exit}' /proc/self/cgroup 2>/dev/null)
  [ -n "$p" ] || { echo 0; return; }
  for base in /sys/fs/cgroup /sys/fs/cgroup/memory; do
    d="$base$p"
    while [ -d "$d" ] && [ "$d" != "$base" ]; do
      for f in "$d/memory.events" "$d/memory.oom_control"; do
        [ -r "$f" ] || continue
        n=$(awk '$1=="oom_kill" {print $2}' "$f")
        [ -n "$n" ] && total=$((total + n))
      done
      case "$d" in */job_"$JID") break ;; esac
      d=$(dirname "$d")
    done
  done
  echo "$total"
}

requeue_bigger() {  # <MB>
  local new=$1 helper sid
  helper="$E4_LOGS/oomfix_$JID.sh"
  cat > "$helper" <<EOF
#!/bin/bash
# Raise job $JID to ${new}M once it is pending again, then release it (written by job.sh).
for i in \$(seq 1 60); do
  st=\$(squeue -h -j $JID -o %T 2>/dev/null)
  if [ "\$st" = PENDING ]; then
    scontrol update JobId=$JID MinMemoryNode=$new && scontrol release $JID && { echo "raised $JID to ${new}M"; exit 0; }
    echo "scontrol refused for $JID" >&2; scontrol release $JID; exit 1
  fi
  sleep 10
done
echo "job $JID never became pending (last state \$st)" >&2; exit 1
EOF
  sid=$(sbatch --parsable "${E4_FLAGS[@]}" -n 1 -c 1 --mem=1G --time=00:15:00 \
        -J "e4b_oomfix_$MID" --output="$E4_LOGS/%x-%j.out" "$helper") || return 1
  echo "== oom: helper job $sid raises $JID to ${new}M; requeuehold $JID"
  scontrol requeuehold "$JID" || { scancel "$sid"; return 1; }
  sleep 120  # the requeue ends this script
  return 1
}

case "$MODE" in
  prep|count)
    MID=${1:?measurement_id}; CAT=${2:?catalogue}; shift 2
    OOM_MEM=""; GATES=()
    while [ $# -gt 0 ]; do
      case "$1" in
        --oom-mem) OOM_MEM=$2; shift 2 ;;
        --gates) GATES=(--gates); shift ;;
        *) echo "job.sh: unknown option $1" >&2; exit 2 ;;
      esac
    done
    mkdir -p "$E4_WORK/$MID"
    echo "$(date -u +%FT%TZ) start $MODE job=$JID restart=${SLURM_RESTART_COUNT:-0}" >> "$E4_WORK/$MID/progress_$MODE.txt"
    python -m epi4d build "$MID" --config "$CFG" --catalogue "$CAT" --stage "$MODE" ${GATES[@]+"${GATES[@]}"}
    rc=$?
    echo "$(date -u +%FT%TZ) end $MODE job=$JID rc=$rc" >> "$E4_WORK/$MID/progress_$MODE.txt"
    if [ $rc -ne 0 ] && [ "$MODE" = prep ] && [ -n "$OOM_MEM" ]; then
      ev=$(oom_events)
      cur=${SLURM_MEM_PER_NODE:-0}
      echo "== prep failed rc=$rc oom_kill=$ev mem=${cur}M restart=${SLURM_RESTART_COUNT:-0}"
      if { [ $rc -eq 137 ] || [ "$ev" -gt 0 ]; } && [ "${SLURM_RESTART_COUNT:-0}" -eq 0 ] \
         && [ "$cur" -lt "$OOM_MEM" ]; then
        requeue_bigger "$OOM_MEM"
        echo "== oom: the cluster refused the requeue; submit.py retry-oom resubmits this prep" >&2
        exit 137
      fi
    fi
    exit $rc
    ;;
  listdone)
    OUT=${1:?out file}
    mkdir -p "$(dirname "$OUT")"
    find "$E4_WORK" -mindepth 2 -maxdepth 2 -name meta.json -printf '%h\n' 2>/dev/null \
      | xargs -r -n1 basename | sort > "$OUT.tmp" && mv "$OUT.tmp" "$OUT"
    echo "== listdone $(wc -l < "$OUT") ids -> $OUT"
    ;;
  digest)
    OUT=${1:?out file}; IDS=${2:?ids file}
    python -m epi4d collect digest --config "$CFG" --ids "$IDS" --out "$OUT"
    ;;
  collect)
    OUT=${1:?out dir}
    python -m epi4d collect --config "$CFG" --out "$OUT"
    ;;
  *)
    echo "job.sh: unknown mode $MODE" >&2; exit 2 ;;
esac
rc=$?
echo "== done $MODE rc=$rc $(date -u +%FT%TZ)"
exit $rc
