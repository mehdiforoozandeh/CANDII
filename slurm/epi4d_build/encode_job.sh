#!/bin/bash
# Step E array task: one work unit of configs/epi4d_build/encode/units.tsv (tools/epi4d_build/encode_unit.py).
#
#   sbatch --array=0-N%T ... encode_job.sh <kit> <config> <unit list> [par] [keep ids file]
#
# The task index picks the unit from <unit list> (one unit id per line). The environment is the
# existing t405 one of the cluster (config keys conda_sh, env_counts, sif); nothing is installed.
# With EPI4D_GATE=1 the task runs `epi4d build <id> --stage count --gates` (gate (b) and gate (a))
# on the measurement id at line IDX+1 of <unit list>; its work directory must still exist.
# With EPI4D_ENV_TAR set (Solar preemptible nodes), a node that lacks the conda tree at the config's
# path unpacks that tar of the same tree (same absolute path, so no relocation) before it starts.
# Second pass: EPI4D_UNITS (units file) and EPI4D_CATALOGUE (catalogue dir), both relative to the
# kit, and EPI4D_FRAGLENS (absolute path) override the first-pass defaults.
# EPI4D_POOL=fetch|count runs tools/epi4d_build/encode_pool.py instead (<unit list> = the pool's
# queue.tsv; EPI4D_POOL_HOURS = the job's wall time in hours; EPI4D_STREAMS = fetch streams;
# EPI4D_BUFFER_TB = the staged-bytes cap in TB).
set -uo pipefail
KIT=${1:?kit}; CFG=${2:?config}; LIST=${3:?unit list}; PAR=${4:-3}; KEEP=${5:-}
IDX=${SLURM_ARRAY_TASK_ID:?not an array task}

eval "$(python3 - "$CFG" <<'PY'
import json, shlex, sys
c = json.load(open(sys.argv[1]))
for k in ("root", "work", "dl", "reads", "store", "conda_sh", "env_counts", "sif", "cluster"):
    print(f"E4_{k.upper()}={shlex.quote(str(c[k]))}")
PY
)" || { echo "encode_job.sh: cannot read $CFG" >&2; exit 2; }

if [ -n "${EPI4D_ENV_TAR:-}" ] && [ ! -f "$E4_CONDA_SH" ]; then
  ENVROOT=${EPI4D_ENV_ROOT:?EPI4D_ENV_ROOT}
  mkdir -p "$ENVROOT" && ( flock 9; [ -f "$E4_CONDA_SH" ] || tar -xf "$EPI4D_ENV_TAR" -C "$ENVROOT" ) 9>"$ENVROOT.lock"
fi
if [ -n "${EPI4D_SIF_SRC:-}" ] && [ ! -f "$E4_SIF" ]; then
  mkdir -p "$(dirname "$E4_SIF")" && ( flock 9; [ -f "$E4_SIF" ] || { cp "$EPI4D_SIF_SRC" "$E4_SIF.part" && mv "$E4_SIF.part" "$E4_SIF"; } ) 9>"$E4_SIF.lock"
fi

mkdir -p "$E4_WORK" "$E4_DL" "$E4_READS" "$E4_STORE" "$E4_ROOT/tmp"
export HOME="$E4_ROOT/home" TMPDIR="$E4_ROOT/tmp" PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
mkdir -p "$HOME" "$TMPDIR"
export SINGULARITY_CACHEDIR="$TMPDIR/sing" APPTAINER_CACHEDIR="$TMPDIR/sing"
if [ "$E4_CLUSTER" = nibi ] || [ "$E4_CLUSTER" = fir ]; then
  type module >/dev/null 2>&1 || { set +u; source /etc/profile >/dev/null 2>&1; set -u; }
  set +u; module load apptainer/1.4.5 >/dev/null 2>&1; set -u
fi
if [ -z "$E4_CONDA_SH" ]; then  # Fir: an existing virtualenv (env_counts), no conda
  set +u; module load python/3.10 >/dev/null 2>&1; source "$E4_ENV_COUNTS/bin/activate"; rc=$?; set -u
else
  set +u; source "$E4_CONDA_SH" && conda activate "$E4_ENV_COUNTS"; rc=$?; set -u
fi
[ $rc -eq 0 ] || { echo "encode_job.sh: conda activate $E4_ENV_COUNTS failed" >&2; exit 2; }
export PYTHONPATH="$KIT/tools" EPI4D_CODE_COMMIT=$(basename "$KIT")
# Solar lab quota (foreman 2026-12-21): with EPI4D_CAP_TB set, wait (10 min steps, up to 12 h) while
# our usage under EPI4D_CAP_DIR is within 0.1 TB of the cap; staged BAMs stay on node-local disk
if [ -n "${EPI4D_CAP_TB:-}" ]; then
  for i in $(seq 1 72); do
    used=$(du -sb "${EPI4D_CAP_DIR:?EPI4D_CAP_DIR}" 2>/dev/null | cut -f1)
    python3 -c "import sys; sys.exit(0 if ${used:-0} < (${EPI4D_CAP_TB} - 0.1) * 1e12 else 1)" && break
    echo "== cap: ${used} bytes under $EPI4D_CAP_DIR, cap ${EPI4D_CAP_TB} TB: wait $(date -u +%FT%TZ)"
    [ "$i" = 72 ] && { echo "== cap: still full after 12 h"; exit 75; }
    sleep 600
  done
fi
echo "== epi4d_encode task $IDX job ${SLURM_JOB_ID:-} restart ${SLURM_RESTART_COUNT:-0} host $(hostname) $(date -u +%FT%TZ)"
if [ -n "${EPI4D_POOL:-}" ]; then  # fetch or count pool task: <unit list> is the pool queue.tsv
  python "$KIT/tools/epi4d_build/encode_pool.py" "$EPI4D_POOL" --kit "$KIT" --queue "$LIST" \
    --pool "$(dirname "$LIST")" --par "$PAR" ${EPI4D_STREAMS:+--streams "$EPI4D_STREAMS"} \
    ${EPI4D_BUFFER_TB:+--buffer "${EPI4D_BUFFER_TB}e12"}
  rc=$?; echo "== pool $EPI4D_POOL end rc=$rc $(date -u +%FT%TZ)"; exit $rc
fi
if [ "${EPI4D_GATE:-0}" = 1 ]; then  # gate (b) on a kept measurement: <unit list> holds measurement ids
  MID=$(sed -n "$((IDX + 1))p" "$LIST")
  STATUS=$(python3 -c "import json;c=json.load(open('$CFG'));print(c.get('status_root') or c['root'])")
  mkdir -p "$STATUS/gates"
  python -m epi4d build "$MID" --config "$CFG" --catalogue "$KIT/configs/epi4d_build/encode/catalogue" \
    --stage count --gates > "$STATUS/gates/$MID.log" 2>&1
  rc=$?
  cp "$E4_WORK/$MID/gates.json" "$STATUS/gates/$MID.gates.json" 2>/dev/null
  echo "== gate $MID rc=$rc $(date -u +%FT%TZ)"; exit $rc
fi
python "$KIT/tools/epi4d_build/encode_unit.py" --kit "$KIT" --config "$CFG" \
  --units "$KIT/${EPI4D_UNITS:-configs/epi4d_build/encode/units.tsv}" --list "$LIST" --index "$IDX" \
  --par "$PAR" --catalogue "${EPI4D_CATALOGUE:-configs/epi4d_build/encode/catalogue}" \
  ${EPI4D_FRAGLENS:+--fraglens "$EPI4D_FRAGLENS"} ${KEEP:+--keep "$KEEP"}
rc=$?
echo "== end rc=$rc $(date -u +%FT%TZ)"
exit $rc
