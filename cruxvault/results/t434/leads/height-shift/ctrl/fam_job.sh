#!/bin/bash
# Control retrain, scoring step. Runs the height-shift scorer over the three stored baseline seeds
# and the control run, for all 43 validation targets, on chromosomes 21 and 8.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=00:50:00
set -euo pipefail
exec 2>&1
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
W=/scratch/mforooz/t434/leads/height-shift
C=$W/ctrl
echo "=== t434 ctrl fam job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
source "$SLURM_TMPDIR/venv_kit/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
mkdir -p "$C/fam" "$C/logs"
mapfile -t ALL < <(tail -n +2 "$C/code/targets.tsv" | cut -f1)
echo "targets: ${#ALL[@]}"
for i in 0 1 2 3; do
  SEL=(); for j in "${!ALL[@]}"; do [ $((j % 4)) -eq $i ] && SEL+=("${ALL[$j]}"); done
  python "$C/code/fam_ctrl.py" "$KIT" "$C/fam" "${SEL[@]}" \
    > "$C/logs/fam_${SLURM_JOB_ID:-local}_$i.log" 2>&1 &
done
wait
ls "$C/fam" | wc -l
python "$C/code/analyze_ctrl.py" "$C/fam" "$C"
echo "=== done $(date -u)"
