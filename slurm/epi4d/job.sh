#!/bin/bash
# One Epi4D cluster job (t405, chunk C12). submit.py writes the sbatch lines; never run on a login
# node.
#
#   job.sh <kit> <config> prep  <measurement_id> <catalogue>
#   job.sh <kit> <config> count <measurement_id> <catalogue> [--gates]
#   job.sh <kit> <config> ctlprep <control unit> <catalogue>   base prep of a control unit outside
#                                                              measurements.tsv (decision A42)
#   job.sh <kit> <config> listdone <out file>        ids whose work/<id>/meta.json exists
#   job.sh <kit> <config> digest   <out file> <ids file>   rule 11 digest of every view h5
#   job.sh <kit> <config> collect  <out dir>          cost and step tables (epi4d collect)
#
# <kit> is <code>/<sha>, the tree push_kit.sh sent. Every path comes from <config>.
# On Solar, submit.py sends `--wrap 'bash <kit>/slurm/epi4d/job.sh ...'`: the kit is on the node's
# /localscratch, which sbatch on the submit host cannot read (decision A42).
# Out of memory (foreman decision A34): the job does not requeue itself and never queries the
# scheduler. A prep that dies of memory ends OUT_OF_MEMORY (or exit 137); `submit.py retry-oom`,
# run once per status check, resubmits it once at the higher size.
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
PY
)" || { echo "job.sh: cannot read $CFG" >&2; exit 2; }

[ -f "$E4_ROOT/env/epi4d_env.sh" ] && { set +u; source "$E4_ROOT/env/epi4d_env.sh"; set -u; }
set +u; source "$E4_CONDA_SH" && conda activate "$E4_ENV_COUNTS"; rc=$?; set -u
[ $rc -eq 0 ] || { echo "job.sh: conda activate $E4_ENV_COUNTS failed" >&2; exit 2; }
export PYTHONPATH="$KIT/tools${PYTHONPATH:+:$PYTHONPATH}" PYTHONUNBUFFERED=1
JID=${SLURM_JOB_ID:-none}
echo "== e4b $MODE $* cluster=$E4_CLUSTER job=$JID restart=${SLURM_RESTART_COUNT:-0} host=$(hostname) $(date -u +%FT%TZ)"

case "$MODE" in
  prep|count|ctlprep)
    MID=${1:?measurement_id}; CAT=${2:?catalogue}; shift 2
    GATES=()
    while [ $# -gt 0 ]; do
      case "$1" in
        --gates) GATES=(--gates); shift ;;
        *) echo "job.sh: unknown option $1" >&2; exit 2 ;;
      esac
    done
    mkdir -p "$E4_WORK/$MID"
    echo "$(date -u +%FT%TZ) start $MODE job=$JID restart=${SLURM_RESTART_COUNT:-0}" >> "$E4_WORK/$MID/progress_$MODE.txt"
    if [ "$MODE" = ctlprep ]; then
      python "$KIT/slurm/epi4d/submit.py" prep-control "$MID" --config "$CFG" --catalogue "$CAT"
    else
      python -m epi4d build "$MID" --config "$CFG" --catalogue "$CAT" --stage "$MODE" ${GATES[@]+"${GATES[@]}"}
    fi
    rc=$?
    echo "$(date -u +%FT%TZ) end $MODE job=$JID rc=$rc" >> "$E4_WORK/$MID/progress_$MODE.txt"
    [ $rc -eq 137 ] && echo "== $MODE ended with exit 137 (out of memory); submit.py retry-oom resubmits a prep once" >&2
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
