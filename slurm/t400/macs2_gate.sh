#!/bin/bash
# t400 gate: a real MACS2 treat_pileup (no --SPMR) of one measurement's reads against its stored
# extended counts, sampled at every bin centre (`extended_counts.py macs2gate`).
#
#   sbatch --job-name=t400_gate_<id> --output=<logs>/%x_%j.out \
#       <kit>/slurm/t400/macs2_gate.sh <kit dir> <measurement id> <ext.tsv> <store root> \
#       <gate out dir> --work-root <prefix> [--testbed-root <dir>] [--measurements <dir>] \
#       [--sif <pipeline image>]
#
# MACS2: `--sif` runs the pipeline image's own macs2 (chip-seq-pipeline2 v2.2.2: MACS2 2.2.4);
# without it the Alliance wheel MACS2 2.2.9.1 (the 2.2.8 wheel fails to import: undefined __log10_finite) is installed into the job venv. Both halves of the
# read set go in as `-t` (counts.h5 = pr1 + pr2). The callpeak line is chip-seq-pipeline2's signal
# step minus `--SPMR` and the control: `-f BED -g hs --nomodel --shift S --extsize D
# --keep-dup all -B`, S and D from the measurement's ext row.
#SBATCH --account=def-maxwl
#SBATCH --job-name=t400_gate
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=48000M
#SBATCH --gres=none

set -uo pipefail
USAGE="usage: macs2_gate.sh <kit dir> <measurement id> <ext.tsv> <store root> <gate out dir> --work-root <prefix> [--testbed-root <dir>] [--measurements <dir>] [--sif <image>]"
KIT="${1:?$USAGE}"; MID="${2:?$USAGE}"; EXT="${3:?$USAGE}"; STORE="${4:?$USAGE}"; GOUT="${5:?$USAGE}"
shift 5
MEAS=/scratch/mforooz/onion/measurements
WORK_ROOT=""; TESTBED=""; SIF=""
while [ $# -gt 0 ]; do
  case "$1" in
    --work-root) WORK_ROOT="$2"; shift 2 ;;
    --testbed-root) TESTBED="$2"; shift 2 ;;
    --measurements) MEAS="$2"; shift 2 ;;
    --sif) SIF="$2"; shift 2 ;;
    *) echo "unknown argument $1; $USAGE" >&2; exit 2 ;;
  esac
done
KIT=$(cd "$KIT" && pwd)
mkdir -p "$GOUT"
echo "=== t400 gate $MID job ${SLURM_JOB_ID:-none} host=$(hostname) kit=$KIT $(date -u)"
cat "$KIT/.kit_stamp" 2>/dev/null || true

set +u; module load python/3.10.13; set -u
{ virtualenv --no-download "$SLURM_TMPDIR/venv" &&
  source "$SLURM_TMPDIR/venv/bin/activate" &&
  pip install -q --no-index --upgrade pip &&
  pip install -q --no-index -r "$KIT/requirements-fir.txt" &&
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"; } ||
  { echo "macs2_gate.sh: venv setup failed"; exit 3; }
source "$SLURM_TMPDIR/venv/bin/activate"
cd "$KIT"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
source "$KIT/slurm/_kit_pin.sh"

# read files (both halves) and the ext row, from the same code the builder uses
mapfile -t INFO < <(python - "$MID" "$EXT" "$MEAS" "$WORK_ROOT" "$TESTBED" <<'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, "tools")
from onion_data import read_starts as RS
from onion_data import extended_counts as EC
mid, ext, meas, work, tb = sys.argv[1:6]
row = EC.load_ext(ext)[mid]
prov = json.loads((Path(meas) / mid / "provenance.json").read_text())
p = RS.halves_paths(prov, work or None, tb or None)
print(row["shift"]); print(row["extsize"])
for h in RS.HALVES:
    for f in p[h]:
        print(f)
PY
)
SHIFT="${INFO[0]}"; SIZE="${INFO[1]}"; TAS=("${INFO[@]:2}")
[ "${#TAS[@]}" -gt 0 ] || { echo "no read files for $MID"; exit 2; }
W="$SLURM_TMPDIR/macs2"; mkdir -p "$W"
ARGS=(callpeak -t "${TAS[@]}" -f BED -g hs --nomodel --shift "$SHIFT" --extsize "$SIZE"
      --keep-dup all -B -n "$MID" --outdir "$W")
echo "macs2 ${ARGS[*]}"
if [ -n "$SIF" ]; then
  set +u; module load apptainer; set -u
  apptainer exec -B /scratch -B /project -B "$SLURM_TMPDIR" "$SIF" macs2 --version
  apptainer exec -B /scratch -B /project -B "$SLURM_TMPDIR" "$SIF" macs2 "${ARGS[@]}" 2> "$W/macs2.log"
  r=$?
else
  pip install -q --no-index "MACS2==2.2.9.1" || { echo "MACS2 wheel install failed"; exit 3; }
  macs2 --version
  macs2 "${ARGS[@]}" 2> "$W/macs2.log"
  r=$?
fi
tail -5 "$W/macs2.log"
[ "$r" -eq 0 ] || { echo "macs2 exit $r"; exit 1; }
python tools/onion_data/extended_counts.py macs2gate --counts "$STORE/$MID/counts.h5" \
    --bdg "$W/${MID}_treat_pileup.bdg" --out "$GOUT/$MID.gate.json"
g=$?
cp "$W/macs2.log" "$GOUT/$MID.macs2.log"
echo "=== done gate exit=$g $(date -u)"
exit $g
