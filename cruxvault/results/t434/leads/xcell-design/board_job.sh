#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --gres=none
#SBATCH --cpus-per-task=2
#SBATCH --mem=8000M
# usage: sbatch --array=0-8 --time=00:20:00 -J t434_xcell-design_board board_job.sh
# Task i scores targets 5i..5i+4 of the validation board, five arms each, on the pilot chromosomes:
# recipe materialize (no ceiling, the recipe's fitted shrinkage, the view as the store) and then the
# frozen scorer's measures (tools.t434.xcell_attn score), the code path of the pilot boards on record.
set -euo pipefail
exec 2>&1
L=/scratch/mforooz/t434/leads/xcell-design
KIT=/project/def-maxwl/mforooz/onion_kit/T434LBIGGERMODEL
W=/scratch/mforooz/t434/valboard
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
R=cruxvault/results/t434
CH=chr1,chr8,chr21
I=${SLURM_ARRAY_TASK_ID:-0}
echo "=== t434 xcell-design board job ${SLURM_JOB_ID:-local} task $I host=$(hostname) $(date -u)"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_bm"
source "$SLURM_TMPDIR/venv_bm/bin/activate"
pip install -q --no-index h5py
cd "$KIT"
export PYTHONPATH="$KIT/src:$KIT"
V=$SLURM_TMPDIR/views
for J in $(seq $((I * 5)) $((I * 5 + 4))); do
  TRACK=$(awk -F'\t' -v i="$J" 'NR == i + 2 {print $1}' "$W/targets.tsv")
  [ -n "$TRACK" ] || continue
  python "$L/code/board_views.py" "$KIT" "$V" "$TRACK"
  for NAME in model blend_0.625 blend_0.25 qm_0.625 qm_0.25; do
    S=$L/board/scores/$NAME/$TRACK.tsv
    [ -s "$S" ] && { echo "skip $NAME $TRACK"; continue; }
    t0=$(date +%s)
    OUT=$SLURM_TMPDIR/r_$NAME
    python -m tools.t434.recipe materialize --recipe "$R/recipe/recipe_v1.json" \
      --store "$V/$NAME" --fused-store "$V/$NAME" --targets "$W/targets.tsv" --task-id "$J" \
      --truth validation --tables "$TABLES" --avg-ctl "$AVGCTL" \
      --loco-fits "$R/valboard/fits/loco_late.json" --cap-override inf --rho-scale 1 \
      --chroms "$CH" --out "$OUT"
    mkdir -p "$L/board/scores/$NAME" "$L/board/json/$NAME"
    python -m tools.t434.xcell_attn score --npy "$OUT/raw/$TRACK/$TRACK.npy" --track "$TRACK" \
      --arm "$NAME" --chroms "$CH" --out "$S.tmp"
    cp "$OUT/raw/$TRACK/$TRACK.npy.json" "$L/board/json/$NAME/"
    mv "$S.tmp" "$S"; rm -rf "$OUT"
    echo "TIMING $TRACK $NAME s=$(($(date +%s) - t0))"
  done
  rm -rf "$V"
done
echo "=== done $(date -u)"
