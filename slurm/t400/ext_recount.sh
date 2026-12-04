#!/bin/bash
# t400: ENCODE-convention (MACS2 treat_pileup) recount of the plan rows of one array task, inside
# an ONION code kit. A copy of slurm/t392/rs_recount.sh that calls extended_counts.py.
#
#   sbatch --job-name=t400_<name> --array=1-<tasks> --output=<logs>/%x_%A_%a.out \
#       <kit>/slurm/t400/ext_recount.sh <kit dir> <plan.tsv> --ext-table <ext.tsv> \
#       --work-root <prefix> --out <store root> [--testbed-root <dir>] [--measurements <dir>]
#
# <plan.tsv>: header with columns `task` and `measurement_id` (the t392 plans). The rows whose
# `task` equals $SLURM_ARRAY_TASK_ID run, one `extended_counts.py run` each. A measurement whose
# provenance.json records a passed overlap gate is skipped. One line per measurement: passed, id,
# wall seconds, peak RSS (kB), n_differing (counts, pr1, pr2). Exit 1 when any measurement fails.
#SBATCH --account=def-maxwl
#SBATCH --job-name=t400_recount
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=24000M
#SBATCH --gres=none

set -uo pipefail
USAGE="usage: ext_recount.sh <kit dir> <plan.tsv> --ext-table <ext.tsv> --work-root <prefix> --out <store root> [--testbed-root <dir>] [--measurements <dir>]"
KIT="${1:?$USAGE}"
PLAN="${2:?$USAGE}"
shift 2
MEAS=/scratch/mforooz/onion/measurements
WORK_ROOT=""
TESTBED_ARGS=()
OUT=""
EXT=""
while [ $# -gt 0 ]; do
  case "$1" in
    --work-root) WORK_ROOT="$2"; shift 2 ;;
    --out) OUT="$2"; shift 2 ;;
    --testbed-root) TESTBED_ARGS=(--testbed-root "$2"); shift 2 ;;
    --measurements) MEAS="$2"; shift 2 ;;
    --ext-table) EXT="$2"; shift 2 ;;
    *) echo "unknown argument $1; $USAGE" >&2; exit 2 ;;
  esac
done
[ -n "$WORK_ROOT" ] && [ -n "$OUT" ] && [ -f "$EXT" ] || { echo "$USAGE" >&2; exit 2; }
TASK="${SLURM_ARRAY_TASK_ID:?ext_recount.sh runs as an array task}"
KIT=$(cd "$KIT" && pwd)
PLAN=$(cd "$(dirname "$PLAN")" && pwd)/$(basename "$PLAN")
[ -f "$KIT/tools/onion_data/extended_counts.py" ] || { echo "no extended_counts.py in $KIT" >&2; exit 2; }
[ -f "$PLAN" ] || { echo "no plan $PLAN" >&2; exit 2; }
echo "=== t400 recount task $TASK job ${SLURM_JOB_ID:-none} host=$(hostname) kit=$KIT plan=$PLAN $(date -u)"
cat "$KIT/.kit_stamp" 2>/dev/null || true

set +u; module load python/3.10.13; set -u
{ virtualenv --no-download "$SLURM_TMPDIR/venv" &&
  source "$SLURM_TMPDIR/venv/bin/activate" &&
  pip install -q --no-index --upgrade pip &&
  pip install -q --no-index -r "$KIT/requirements-fir.txt" &&
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"; } ||
  { echo "ext_recount.sh: venv setup failed"; echo "[onion-run] exit=3"; exit 3; }
source "$SLURM_TMPDIR/venv/bin/activate"
cd "$KIT"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
source "$KIT/slurm/_kit_pin.sh"

# the measurement ids of this task, from the header-named columns
mapfile -t IDS < <(python - "$PLAN" "$TASK" <<'PY'
import csv, sys
with open(sys.argv[1], newline="") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        if row["task"].strip() == sys.argv[2]:
            print(row["measurement_id"].strip())
PY
)
[ "${#IDS[@]}" -gt 0 ] || { echo "no plan rows for task $TASK"; echo "[onion-run] exit=2"; exit 2; }

# status line of one store folder: "<passed 0|1> <id> <wall_s> <peak_rss_kb> <n_diff,..>"
summary() {
  python - "$1" <<'PY'
import json, sys
from pathlib import Path
d = Path(sys.argv[1])
try:
    p = json.loads((d / "provenance.json").read_text())
    o = p["outputs"]
    names = ("counts.h5", "pr1.h5", "pr2.h5")
    ok = p["gate_passed"] and all(o[n]["overlap_gate"]["n_differing"] == 0 for n in names)
    nd = ",".join(str(o[n]["overlap_gate"]["n_differing"]) for n in names)
    print(int(ok), d.name, p["wall_s"], p["peak_rss_kb"], nd)
except Exception as e:  # no or partial record
    print(0, d.name, "NA", "NA", f"no-record:{type(e).__name__}")
PY
}

rc=0
for MID in "${IDS[@]}"; do
  read -r PASSED LINE <<<"$(summary "$OUT/$MID")"
  if [ "$PASSED" = 1 ]; then
    echo "[t400] skip $LINE"
    continue
  fi
  python tools/onion_data/extended_counts.py run --measurement "$MID" --measurements "$MEAS" \
      --ext-table "$EXT" --work-root "$WORK_ROOT" "${TESTBED_ARGS[@]}" --out "$OUT"
  r=$?
  read -r PASSED LINE <<<"$(summary "$OUT/$MID")"
  echo "[t400] $LINE exit=$r"
  [ "$r" -eq 0 ] && [ "$PASSED" = 1 ] || rc=1
done
echo "=== done $(date -u)"
echo "[onion-run] exit=$rc"
exit $rc
