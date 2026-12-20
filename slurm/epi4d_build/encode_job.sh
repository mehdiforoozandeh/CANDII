#!/bin/bash
# Step E array task: one work unit of configs/epi4d_build/encode/units.tsv (tools/epi4d_build/encode_unit.py).
#
#   sbatch --array=0-N%T ... encode_job.sh <kit> <config> <unit list> [par] [keep ids file]
#
# The task index picks the unit from <unit list> (one unit id per line). The environment is the
# existing t405 one of the cluster (config keys conda_sh, env_counts, sif); nothing is installed.
# With EPI4D_ENV_TAR set (Solar preemptible nodes), a node that lacks the conda tree at the config's
# path unpacks that tar of the same tree (same absolute path, so no relocation) before it starts.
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
if [ "$E4_CLUSTER" = nibi ]; then
  type module >/dev/null 2>&1 || { set +u; source /etc/profile >/dev/null 2>&1; set -u; }
  set +u; module load apptainer/1.4.5 >/dev/null 2>&1; set -u
fi
set +u; source "$E4_CONDA_SH" && conda activate "$E4_ENV_COUNTS"; rc=$?; set -u
[ $rc -eq 0 ] || { echo "encode_job.sh: conda activate $E4_ENV_COUNTS failed" >&2; exit 2; }
export PYTHONPATH="$KIT/tools" EPI4D_CODE_COMMIT=$(basename "$KIT")
echo "== epi4d_encode task $IDX job ${SLURM_JOB_ID:-} restart ${SLURM_RESTART_COUNT:-0} host $(hostname) $(date -u +%FT%TZ)"
python "$KIT/tools/epi4d_build/encode_unit.py" --kit "$KIT" --config "$CFG" \
  --units "$KIT/configs/epi4d_build/encode/units.tsv" --list "$LIST" --index "$IDX" --par "$PAR" \
  ${KEEP:+--keep "$KEEP"}
rc=$?
echo "== end rc=$rc $(date -u +%FT%TZ)"
exit $rc
