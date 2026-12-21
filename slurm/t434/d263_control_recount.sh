#!/bin/bash
#SBATCH --job-name=t434_d263_ctl204b
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=6
#SBATCH --mem=48000M
#SBATCH --time=01:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/t434_rebuild/encode3_d263/%x.%j.out
# D263: C25M22 takes replicate 1's ENCODE3 length (210), so the control ENCSR720GSE's documented
# mean moves from 208 to 204 (encode3_ext.py, ONE_REPLICATE). Recount its 8 rows at 204 into a
# fresh store; they replace the 208 directories in measurements_ext_e3 after their gate passes.
set -uo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T434LHPO
E3=/scratch/mforooz/t434_rebuild/encode3_d263
set +u; module load python/3.10.13; set -u
virtualenv --no-download "$SLURM_TMPDIR/venv" >/dev/null &&
  source "$SLURM_TMPDIR/venv/bin/activate" &&
  pip install -q --no-index --upgrade pip &&
  pip install -q --no-index -r "$KIT/requirements-fir.txt" &&
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt" ||
  { echo "venv setup failed"; exit 3; }
cd "$KIT"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
grep '^ENCSR720GSE\.' $E3/recount.txt | xargs -P 6 -I{} python tools/onion_data/extended_counts.py run \
  --measurement {} --measurements /scratch/mforooz/onion/measurements --ext-table $E3/ext_encode3.tsv \
  --work-root /scratch/mforooz/t400/work --out $E3/store
echo "exit $?"
grep -l '"gate_passed": true' $E3/store/*/provenance.json | wc -l
