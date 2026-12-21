#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=t434_c25m22_reps
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000M
#SBATCH --time=3:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/t434_fetch/c25m22_reps_%j.out
# t434, C25M22 (ENCSR539TKY, row 117): the replicate measurements br1.base and br2.base. The build
# list's row 117 never asked for them (the old build had one replicate), but the census lists
# them as absent and both replicates are now staged. A COPY of the build list extends row 117's
# expected_measurements with the two; the shared build list is not edited. The read sets of both
# replicates already exist from job 30863697, so this writes the two measurement directories.
# Then verify on a directory of symlinks to the eight new measurements only: the row's verify in
# 30863697 failed on the replicate-1-only ablation arms se/crop36/crop50, whose read sets were
# never on Nibi, not on anything this build made.
set -uo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T434C23b
BL0=/project/def-maxwl/mforooz/ONION/eic/build_list.tsv
BL=/scratch/mforooz/t434_fetch/build_list_c25m22.tsv
OUT=/scratch/mforooz/onion/measurements
python3 - "$BL0" "$BL" <<'PY'
import csv, sys
rows = list(csv.reader(open(sys.argv[1]), delimiter="\t"))
h = rows[0]; i = h.index("expected_measurements"); r0 = h.index("row")
n = 0
for r in rows[1:]:
    if r[r0] == "117":
        r[i] += ";ENCSR539TKY.br1.uniform.base:counts+pr1+pr2;ENCSR539TKY.br2.uniform.base:counts+pr1+pr2"
        n += 1
assert n == 1
csv.writer(open(sys.argv[2], "w"), delimiter="\t", lineterminator="\n").writerows(rows)
PY
set +u; module load apptainer/1.3.5 python/3.10.13; set -u
virtualenv --no-download "$SLURM_TMPDIR/kitvenv" && source "$SLURM_TMPDIR/kitvenv/bin/activate" &&
  pip install -q --no-index --upgrade pip && pip install -q --no-index -r "$KIT/requirements-fir.txt" &&
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt" &&
  pip install -q --no-index pyBigWig || exit 4
cd "$KIT" && source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
python tools/onion_data/align_views.py run --build-list "$BL" --row 117 \
  --work /scratch/mforooz/onion/work --out "$OUT" --fastq-root /scratch/mforooz/onion/fastq \
  --tmp "$SLURM_TMPDIR/views"
rc=$?; echo "=== views exit=$rc"; [ "$rc" -eq 0 ] || exit "$rc"
V=$SLURM_TMPDIR/verify_set; mkdir -p "$V"
for m in pooled.uniform.base pooled.uniform.depth0.50 pooled.uniform.depth0.25 pooled.uniform.depth0.125 \
         pooled.uniform.nodedup pooled.uniform.mapq0 br1.uniform.base br2.uniform.base; do
  ln -s "$OUT/ENCSR539TKY.$m" "$V/ENCSR539TKY.$m"
done
python tools/onion_data/align_views.py verify --measurements "$V" --experiment ENCSR539TKY
rc=$?; echo "=== verify exit=$rc"; exit "$rc"
