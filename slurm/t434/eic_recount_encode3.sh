#!/bin/bash
#SBATCH --job-name=e3recount
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=6
#SBATCH --mem=48000M
#SBATCH --time=01:30:00
#SBATCH --output=%x.%A_%a.out
# PI ruling D260: recount the measurements in $E3/recount.txt with ENCODE3 fragment lengths
# ($E3/ext_encode3.tsv, made by slurm/t434/eic_rebuild/encode3_ext.py) into a NEW store $STORE.
# The ENCODE4-extended counts stay where the tables point. One round-robin shard per array task,
# six recounts at once (one is ~5.4 GB; REBUILD.md). Skips a measurement whose provenance shows a
# passed gate, so a rerun resumes. Same kit and venv as eic_rebuild_all.sh.
set -uo pipefail
KIT=${KIT:-/project/def-maxwl/mforooz/onion_kit/T434LHPO}
E3=${E3:-/scratch/mforooz/t434_rebuild/encode3}
STORE=${STORE:-/scratch/mforooz/onion/measurements_ext_e3}
MEAS=${MEAS:-/scratch/mforooz/onion/measurements}
XCOR=${XCOR:-/scratch/mforooz/t400/work}
N=${SLURM_ARRAY_TASK_COUNT:-1}; I=${SLURM_ARRAY_TASK_ID:-0}
set +u; module load python/3.10.13; set -u
virtualenv --no-download "$SLURM_TMPDIR/venv" >/dev/null &&
  source "$SLURM_TMPDIR/venv/bin/activate" &&
  pip install -q --no-index --upgrade pip &&
  pip install -q --no-index -r "$KIT/requirements-fir.txt" &&
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt" ||
  { echo "venv setup failed"; exit 3; }
cd "$KIT"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
mkdir -p "$STORE"
awk -v n="$N" -v i="$I" '(NR-1)%n==i' "$E3/recount.txt" > "$SLURM_TMPDIR/mine.txt"
todo="$SLURM_TMPDIR/todo.txt"; : > "$todo"
while read -r m; do
  grep -q '"gate_passed": true' "$STORE/$m/provenance.json" 2>/dev/null || echo "$m" >> "$todo"
done < "$SLURM_TMPDIR/mine.txt"
echo "shard $I/$N: $(wc -l < "$SLURM_TMPDIR/mine.txt") assigned, $(wc -l < "$todo") to run"
xargs -a "$todo" -P 6 -I{} python tools/onion_data/extended_counts.py run \
  --measurement {} --measurements "$MEAS" --ext-table "$E3/ext_encode3.tsv" \
  --work-root "$XCOR" --out "$STORE"
rc=$?
echo "xargs exit $rc"
exit $rc
