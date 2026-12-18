#!/bin/bash
# Lead dnase-fills, post-prediction job body for the THREE-SEED mean (Fir). Differences from
# post_job.sh: the store is cores3_<track> (seed 0 linked from cores_<track>, seeds 1 and 2
# predicted into it), the mean is over seeds 0,1,2, the ridge of ridge_<track> is reused (it does
# not depend on the seed; `fusion ridge` skips an existing file), and the output is w3_<w>.
# Original header:
# Lead dnase-fills, post-prediction job body (Fir). Array task i = row i of $S/targets.tsv.
# Reads kit T434C30 (the kit of the blend-share sweep) read-only; writes only under $S.
# Steps, each exactly as the blend-share sweep (slurm/t434/capsweep_job.sh, SWEEP_KIND=w) does
# them for the other 43 experiments:
#   1. core mean --seeds 0 on this target's own store (one seed: the cap allows one; the
#      `members` attribute of the file records the single member)
#   2. fusion ridge (tools.t434.fusion ridge), the target's neighbor-cell ridge, genome-wide
#   3. for each model share w in $WS: fusion blend at w (node-local disk), recipe materialize
#      --cap-override inf --rho-scale 1, frozen scorer SE.score -> $S/w_<w>/scores/
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
TASK=${SLURM_ARRAY_TASK_ID:-0}
S=/scratch/mforooz/t434/leads/dnase-fills
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
RUN=base_mm_nd_trainonly
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
AVERAGE=/scratch/mforooz/onion/aux/eic_v1_3_average.h5
R=cruxvault/results/t434
WS=${WS:-"1.0 0.625 0.25"}
TRACK=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$S/targets.tsv")
CELL=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $3}' "$S/targets.tsv")
echo "=== dnase-fills post job ${SLURM_JOB_ID:-local} task $TASK $TRACK host=$(hostname) $(date -u)"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_scorer"
source "$SLURM_TMPDIR/venv_scorer/bin/activate"
pip install -q --no-index h5py
cd "$KIT"
export PYTHONPATH="$KIT/src:$KIT"
ST=$S/cores3_$TRACK
mkdir -p "$ST/$RUN"
ln -sfn "$S/cores_$TRACK/$RUN/seed0" "$ST/$RUN/seed0"
t0=$(date +%s)
python -m tools.t434.core mean --store "$ST" --run "$RUN" --seeds 0,1,2 --split val --rule arithmetic
python - "$ST/$RUN/ens_arithmetic/val/$TRACK.h5" <<'PY'
import json, sys, h5py
m = json.loads(h5py.File(sys.argv[1], "r").attrs["members"])["members"]
assert sorted(x["seed"] for x in m) == [0, 1, 2], m
print("members", [x["seed"] for x in m])
PY
VIEW=$S/view3_$TRACK
mkdir -p "$VIEW/$RUN"
ln -sfn "$ST/$RUN/ens_arithmetic" "$VIEW/$RUN/ens_arithmetic"
python -m tools.t434.fusion ridge --targets "$S/targets.tsv" --task-id "$TASK" \
  --tables "$TABLES/measurements.tsv" --average "$AVERAGE" --chroms all --out "$S/ridge_$TRACK"
t1=$(date +%s)
echo "TIMING mean_ridge_s=$((t1 - t0))"
LOCO=()
# LOCO fits exist per cell that has a validation target in the fit grid. Vagina has none, so its
# leave-cell-out fit is the fit on every row, i.e. the recipe's own values (no --loco-fits).
python -c "import json,sys; sys.exit(0 if '$CELL' in json.load(open('$R/valboard/fits/loco_late.json'))['by_cell'] else 1)" \
  && LOCO=(--loco-fits "$R/valboard/fits/loco_late.json")
for w in $WS; do
  OUT=$S/w3_$w
  t2=$(date +%s)
  FS=$SLURM_TMPDIR/fused_$w
  python -m tools.t434.fusion blend --store "$VIEW" --run "$RUN" --split val --chroms all \
    --weight "$w" --out "$FS" --targets "$S/targets.tsv" --task-id "$TASK" --ridge "$S/ridge_$TRACK"
  python -m tools.t434.recipe materialize --recipe "$R/recipe/recipe_v1.json" \
    --store "$ST" --fused-store "$FS" --targets "$S/targets.tsv" --task-id "$TASK" \
    --truth validation --tables "$TABLES" --avg-ctl "$AVGCTL" ${LOCO[@]+"${LOCO[@]}"} \
    --cap-override inf --rho-scale 1 --chroms all --out "$OUT"
  mkdir -p "$OUT/scores"
  python - "$OUT" "$TRACK" <<'PY'
import sys
from pathlib import Path
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
out, track = Path(sys.argv[1]), sys.argv[2]
SE.score(out, "validation", track, out / "raw" / track / f"{track}.npy")
PY
  [ -s "$OUT/scores/validation_$TRACK.tsv" ] || { echo "$TRACK w $w: no score file" >&2; exit 1; }
  rm -f "$OUT/raw/$TRACK/$TRACK.npy"
  rm -rf "$FS"
  echo "TIMING $TRACK w=$w s=$(($(date +%s) - t2))"
done
echo "=== done $(date -u)"
