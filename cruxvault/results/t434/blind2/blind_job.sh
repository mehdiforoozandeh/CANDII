#!/bin/bash
# t434 C23 blind-entry job body (render, score, collect). Runs ON Nibi from a frozen kit (T434C23b);
# submitted only by slurm/t434/submit_blind.sh. Every mode reads the blind truth or a blind core,
# so each first runs `python -m tools.t434.core check-look --look $LOOK` (the gate stamp of the
# look, written on the laptop after `prereg gate`), and the entry also checks that the recipe it
# renders has the sha256 that the look registered.
#
#   blind_job.sh entry <kit> <entry dir> <fused store> <store view>    array task i = target row i
#       for truth in moesm2 (recorded processing) and moesm4 (corrected processing; recipe v2 has
#       moesm4_qn false, so no quantile normalization):
#         recipe materialize --truth <truth> --chroms all (fused core; recipe v2 fits nothing:
#           no ceiling and no shrinkage, a run-type tag cap on the depth covariate, and the
#           mean-matched blend at model share 0.25; mixed control with the class-average
#           training control $AVGCTL)
#           -> $W/render_<truth>/raw/<track>/<track>.npy
#         the frozen scorer's score_entry.score on board <truth> (the scoring half of
#           tools/t406/fair_protocol.py score-raw) -> <entry dir>/scores/<truth>_<track>.tsv
#       A file that exists is not recomputed.
#   blind_job.sh collect <kit> <entry dir>
#       score_ext.py collect --board blind; fair_protocol relabel-moesm4 (the MOESM4 track is raw);
#       tools/t399/board_stats.py (position, scopes all_published and scored_only) -> board_stats.tsv
#   blind_job.sh progress <log> <pattern> <min>   sleeps 25 min; fails on a Traceback or when the
#       log holds fewer than <min> lines with <pattern>
# Scorer env only (python 3.11 scipy-stack, h5py, the frozen scorer of /scratch/mforooz/t399/entry/code).
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
W=/scratch/mforooz/t434/blind2
SCORER=/scratch/mforooz/t399/entry/code
AVGCTL=${AVGCTL:-/scratch/mforooz/t406/F3/avg_control.h5}
RECIPE=cruxvault/results/t434/recipe/recipe_v2.json
echo "=== t434 C23 blind $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
if [ "$MODE" = progress ]; then
  F=${2:?log}; PAT=${3:?pattern}; MIN=${4:?min}
  sleep 1500
  n=$(grep -c -- "$PAT" "$F" 2>/dev/null || true)
  echo "PROGRESS $F: ${n:-0} lines with '$PAT' (need $MIN) $(date -u)"
  if grep -q Traceback "$F" 2>/dev/null; then echo "Traceback in $F"; exit 1; fi
  [ "${n:-0}" -ge "$MIN" ]
  exit
fi
KIT=${2:?kit}; OUT=${3:?entry dir}
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=nibi
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_scorer"
source "$SLURM_TMPDIR/venv_scorer/bin/activate"
pip install -q --no-index h5py
cd "$KIT"
export PYTHONPATH="$KIT/src:$KIT"
: "${LOOK:?LOOK must name the registered look}"
python -m tools.t434.core check-look --look "$LOOK"
case "$MODE" in
  entry)
    FUSED=${4:?fused store}; VIEW=${5:?store view}
    python - "$LOOK" "$RECIPE" <<'PY'
import hashlib, sys
from tools.t434 import core as CO
look, recipe = sys.argv[1], sys.argv[2]
row = CO.read_stamp(look, CO.stamp_path(look))
sha = hashlib.sha256(open(recipe, "rb").read()).hexdigest()
if row["recipe_sha256"] != sha:
    sys.exit(f"{recipe} sha256 {sha[:12]} is not the registered {row['recipe_sha256'][:12]}")
print(f"recipe {sha[:12]} = look {look}")
PY
    TRACK=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$W/targets.tsv")
    [ -n "$TRACK" ] || { echo "task $TASK: no row in $W/targets.tsv"; exit 0; }
    for truth in moesm2 moesm4; do
      raw=$W/render_$truth/raw/$TRACK/$TRACK.npy
      t0=$(date +%s)
      if [ ! -s "$raw" ]; then
        python -m tools.t434.recipe materialize --recipe "$RECIPE" --store "$VIEW" \
          --fused-store "$FUSED" --targets "$W/targets.tsv" --task-id "$TASK" --truth "$truth" \
          --avg-ctl "$AVGCTL" --chroms all --out "$W/render_$truth"
      fi
      t1=$(date +%s)
      if [ ! -s "$OUT/scores/${truth}_$TRACK.tsv" ]; then
        python - "$OUT" "$truth" "$TRACK" "$raw" <<'PY'
import sys
from pathlib import Path
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
out, board, track, raw = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4])
SE.score(out, board, track, raw)
PY
      fi
      echo "TIMING $truth materialize_s=$((t1 - t0)) score_s=$(($(date +%s) - t1))"
    done
    echo "blind entry scored $TRACK" ;;
  collect)
    python "$SCORER/tools/t399/score_ext.py" collect --out "$OUT" --board blind
    python -m tools.t406.fair_protocol relabel-moesm4 --out "$OUT"
    python tools/t399/board_stats.py "$SCORER" "$OUT"
    awk -F'\t' 'NR == 1 || $2 == "all_published"' "$OUT/board_stats.tsv" ;;
  *) echo "mode must be entry, collect or progress" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
