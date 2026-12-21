#!/bin/bash
#SBATCH --job-name=e3finish
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=6
#SBATCH --mem=48000M
#SBATCH --time=02:00:00
#SBATCH --output=%x.%j.out
# Finish the D260 recount after eic_recount_encode3.sh: (1) rerun any row of recount.txt without
# a passed gate; rows with a folder in $E3/meas_shadow read that folder (the replicate tagAligns of
# ENCSR539TKY are not on Fir, so its pooled views read the pooled tagAligns; the overlap gate
# proves the read set identical); (2) run e3_check.py over all rows.
set -uo pipefail
KIT=${KIT:-/project/def-maxwl/mforooz/onion_kit/T434LHPO}
E3=${E3:-/scratch/mforooz/t434_rebuild/encode3}
STORE=${STORE:-/scratch/mforooz/onion/measurements_ext_e3}
MEAS=${MEAS:-/scratch/mforooz/onion/measurements}
XCOR=${XCOR:-/scratch/mforooz/t400/work}
TABLES=${TABLES:-/scratch/mforooz/t434_rebuild/tables/eic_v1_6_acc30of34}
set +u; module load python/3.10.13; set -u
virtualenv --no-download "$SLURM_TMPDIR/venv" >/dev/null &&
  source "$SLURM_TMPDIR/venv/bin/activate" &&
  pip install -q --no-index --upgrade pip &&
  pip install -q --no-index -r "$KIT/requirements-fir.txt" &&
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt" ||
  { echo "venv setup failed"; exit 3; }
cd "$KIT"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
todo="$SLURM_TMPDIR/todo.txt"; : > "$todo"
while read -r m; do
  grep -q '"gate_passed": true' "$STORE/$m/provenance.json" 2>/dev/null || echo "$m" >> "$todo"
done < "$E3/recount.txt"
echo "rows still to run: $(wc -l < "$todo")"
one(){ m=$1; src=$MEAS; [ -d "$E3/meas_shadow/$m" ] && src=$E3/meas_shadow
  python tools/onion_data/extended_counts.py run --measurement "$m" --measurements "$src" \
    --ext-table "$E3/ext_encode3.tsv" --work-root "$XCOR" --out "$STORE"; }
export -f one; export E3 MEAS XCOR STORE
xargs -a "$todo" -P 6 -I{} bash -c 'one {}'
echo "recount exit $?"
python "$E3/e3_check.py" "$TABLES" "$E3/side_encode3.tsv" "$STORE" "$E3/check.tsv"
echo "check exit $?"
