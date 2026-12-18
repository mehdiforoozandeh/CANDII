#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=2
#SBATCH --mem=8000M
# Depth and fragment length of official signal tracks, read off the track (tools/t406/blindtruth.py),
# on training and validation tracks only. Task i handles list rows i*PER .. i*PER+PER-1.
set -euo pipefail
W=/scratch/mforooz/t434/leads/xcell-diagnosis
PER=${PER:-18}
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install -q --no-index pyBigWig
N=$(grep -c . "$W/code/ladder_list.tsv")
for k in $(seq 0 $((PER - 1))); do
  i=$((SLURM_ARRAY_TASK_ID * PER + k)); [ "$i" -lt "$N" ] || break
  python "$W/code/blindtruth.py" run --list "$W/code/ladder_list.tsv" --task-id "$i" --out "$W/ladder" --chroms chr21,chr22 | cut -c1-300
done
echo "=== done $(date -u)"
