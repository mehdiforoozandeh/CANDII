#!/bin/bash
# t434 C27: the no-ridge arm of the genome-wide validation board. The frozen recipe with
# `cross_cell.mode` set to "none" and NOTHING else changed (fork8_noridge/recipe_v1_noridge.json
# differs from recipe_v1.json in that one key; tests/test_t434_icc_recipe.py checks the no-ridge
# recipe passes the cross_cell check, and the arm's NOTES.md records the one-key diff).
#
# The arm needs no fusion stage at all: `recipe.cmd_materialize` takes the fused store only when
# `cross_cell.mode` is "late", so with "none" it reads the plain core store ($STORE). That is why
# this job body exists beside valboard_job.sh, which hard-codes the fused store and recipe v1.
#
#   valboard_noridge_job.sh entry <kit> <entry dir>    array task i = row i of $W/entry.tsv
#       kind model    materialize the no-ridge recipe on the UNFUSED genome-wide core, then the
#                     frozen scorer's score_entry.score on the validation board
#       kind average  skipped: an Average row carries no recipe, so the fused and unfused arms
#                     share the Average scores of the default entry (linked by `collect`)
#   valboard_noridge_job.sh collect <kit> <entry dir> <default entry dir>
#       score_entry collect --board validation on the 43 model scores plus the default entry's
#       2 Average scores, then on the 43 model scores alone (<entry>_43)
# Scorer env only (python 3.11 scipy-stack, h5py, the frozen scorer).
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
W=/scratch/mforooz/t434/valboard
STORE=/scratch/mforooz/t434/cores
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
R=cruxvault/results/t434
RECIPE=$R/arms/fork8_noridge/recipe_v1_noridge.json
echo "=== t434 C27 valboard no-ridge $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
scorer_env() {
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
}
SE_MAIN='import sys
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
sys.exit(SE.main(sys.argv[1:]))'
case "$MODE" in
  entry)
    KIT=${2:?kit}; OUT=${3:?entry dir}
    scorer_env
    row=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1, $2, $3}' "$W/entry.tsv")
    [ -n "$row" ] || { echo "task $TASK: no row in $W/entry.tsv"; exit 0; }
    read -r TRACK KIND J <<< "$row"
    [ "$KIND" = model ] || { echo "skip: $TRACK is kind $KIND (the arm changes only model rows)"; exit 0; }
    if [ -s "$OUT/scores/validation_$TRACK.tsv" ]; then echo "skip: $TRACK scored"; exit 0; fi
    t0=$(date +%s)
    # no --fused-store: cross_cell.mode "none" makes materialize read $STORE, the unfused core
    python -m tools.t434.recipe materialize --recipe "$RECIPE" \
      --store "$STORE" --targets "$W/targets.tsv" --task-id "$J" \
      --truth validation --tables "$TABLES" --avg-ctl "$AVGCTL" \
      --loco-fits "$R/valboard/fits/loco_late.json" --chroms all --out "$OUT"
    t1=$(date +%s)
    python - "$OUT" "$TRACK" <<'PY'
import sys
from pathlib import Path
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
out, track = Path(sys.argv[1]), sys.argv[2]
SE.score(out, "validation", track, out / "raw" / track / f"{track}.npy")
PY
    echo "TIMING materialize_s=$((t1 - t0)) score_s=$(($(date +%s) - t1))" ;;
  collect)
    KIT=${2:?kit}; OUT=${3:?entry dir}; DEF=${4:?default entry dir}
    scorer_env
    n=$(ls "$OUT"/scores/validation_C*M*.tsv 2>/dev/null | wc -l)
    echo "model scores: $n of 43"
    # the 2 Average fills carry no recipe: take the default entry's, score nothing new
    for t in C34M02 C50M02; do
      if [ -s "$DEF/scores/validation_$t.tsv" ] && [ ! -e "$OUT/scores/validation_$t.tsv" ]; then
        ln -s "$DEF/scores/validation_$t.tsv" "$OUT/scores/"
      fi
    done
    python -c "$SE_MAIN" collect --out "$OUT" --board validation
    O43=${OUT%/}_43
    rm -rf "$O43"; mkdir -p "$O43/scores"
    awk -F'\t' 'NR > 1 && $2 == "model" {print $1}' "$W/entry.tsv" | while read -r t; do
      if [ -s "$OUT/scores/validation_$t.tsv" ]; then ln -s "$OUT/scores/validation_$t.tsv" "$O43/scores/"; fi
    done
    python -c "$SE_MAIN" collect --out "$O43" --board validation ;;
  *) echo "mode must be entry or collect" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
