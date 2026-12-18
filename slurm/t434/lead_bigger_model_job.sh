#!/bin/bash
# t434 lead "bigger model": pilot-board scoring body. Runs ON Fir; submitted only by
# slurm/t434/submit_lead_bigger_model.sh. Reads the kit (repo code) and existing stores; writes
# only under $L.
#
#   lead_bigger_model_job.sh score <kit> <chroms> "<arms>"
#       array task i = target i of the validation board's targets.tsv. Each arm is
#       "<name>:<view dir>:<rho mode>"; <view dir>/base_mm_nd_trainonly/ens_arithmetic/val holds
#       the core to render (a symlink to one seed's or the ensemble's core folder). The core is
#       rendered by tools.t434.recipe materialize with no blend (the view is passed as the fused
#       store, so the model is used as is), no ceiling (--cap-override inf), and the recipe's
#       fitted shrinkage (rho mode `fit`, the path of the established pilot projection) or no
#       shrinkage (rho mode `none`, rho = 1). The rendered track is scored on <chroms> with the
#       frozen scorer's nine measures (tools.t434.xcell_attn score)
#       -> $L/pilot/scores/<name>/<track>.tsv
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}; KIT=${2:?kit}
TASK=${SLURM_ARRAY_TASK_ID:-0}
L=/scratch/mforooz/t434/leads/bigger-model
W=/scratch/mforooz/t434/valboard
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
R=cruxvault/results/t434
echo "=== t434 lead bigger-model $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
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
case "$MODE" in
  score)
    CHROMS=${3:?chroms}; ARMS=${4:?arms}
    TRACK=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$W/targets.tsv")
    [ -n "$TRACK" ] || { echo "task $TASK: no target"; exit 0; }
    for arm in $ARMS; do
      IFS=: read -r NAME VIEW RHO <<< "$arm"
      S=$L/pilot/scores/$NAME/$TRACK.tsv
      [ -s "$S" ] && { echo "skip $NAME $TRACK"; continue; }
      case "$RHO" in fit) RS=1 ;; none) RS=1000000 ;; *) echo "rho mode $RHO" >&2; exit 2 ;; esac
      t0=$(date +%s)
      OUT=$SLURM_TMPDIR/r_$NAME
      python -m tools.t434.recipe materialize --recipe "$R/recipe/recipe_v1.json" \
        --store "$VIEW" --fused-store "$VIEW" --targets "$W/targets.tsv" --task-id "$TASK" \
        --truth validation --tables "$TABLES" --avg-ctl "$AVGCTL" \
        --loco-fits "$R/valboard/fits/loco_late.json" --cap-override inf --rho-scale "$RS" \
        --chroms "$CHROMS" --out "$OUT"
      mkdir -p "$L/pilot/scores/$NAME" "$L/pilot/json/$NAME"
      python -m tools.t434.xcell_attn score --npy "$OUT/raw/$TRACK/$TRACK.npy" --track "$TRACK" \
        --arm "$NAME" --chroms "$CHROMS" --out "$S.tmp"
      cp "$OUT/raw/$TRACK/$TRACK.npy.json" "$L/pilot/json/$NAME/"
      mv "$S.tmp" "$S"; rm -rf "$OUT"
      echo "TIMING $TRACK $NAME s=$(($(date +%s) - t0))"
    done ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
