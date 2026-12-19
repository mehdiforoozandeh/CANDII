#!/bin/bash
# Height-shift diagnosis, one small job: checkpoint distances, then one scorer over stored cores.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=01:00:00
set -euo pipefail
exec 2>&1
KIT=/project/def-maxwl/mforooz/onion_kit/T434LXCELLEMBED
W=/scratch/mforooz/t434/leads/height-shift
echo "=== t434 height-shift job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
source "$SLURM_TMPDIR/venv_kit/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
python "$W/code/wdist.py" "$W/wdist.tsv" || echo "WDIST FAILED"
mapfile -t ALL < <(tail -n +2 /scratch/mforooz/t434/leads/xcell-embed/code/targets.tsv | cut -f1)
for i in 0 1 2 3; do
  SEL=(); for j in "${!ALL[@]}"; do [ $((j % 4)) -eq $i ] && SEL+=("${ALL[$j]}"); done
  python "$W/code/fam.py" "$KIT" "$W/fam" "${SEL[@]}" > "$W/logs/fam_${SLURM_JOB_ID:-local}_$i.log" 2>&1 &
done
wait
ls "$W/fam" | wc -l
echo "=== done $(date -u)"
