#!/bin/bash
# t434 ceiling sweep on the genome-wide EIC validation board (Fir). Submitted only by
# slurm/t434/submit_capsweep.sh. It changes one step after prediction (the per-assay ceiling) and
# reads the kept fused prediction store; it never writes to that store.
#
#   capsweep_job.sh sweep <kit> <sweep dir>     array task i = model row i of $W/entry.tsv.
#       For each ceiling of CEILS, largest first: `recipe materialize --cap-override <c>` (LOCO rho
#       unchanged), then the frozen scorer -> <sweep>/cap_<c>/scores/validation_<track>.tsv.
#       A ceiling that leaves the track identical to the next larger one copies that score.
#       The rendered track is removed after it is scored (465 MB each); its json is kept.
#   capsweep_job.sh collect <kit> <sweep dir> <fill entry>   the board of every cap_<c> folder,
#       with the 2 round-1 Average fills linked from <fill entry>
#   capsweep_job.sh compose <kit> <sweep dir> <fill entry> <name> <choice.tsv>
#       <sweep>/<name>: each track's score linked from the ceiling choice.tsv names (track, ceiling),
#       plus the 2 fills, then the board
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}; KIT=${2:?kit}; SW=${3:?sweep dir}
TASK=${SLURM_ARRAY_TASK_ID:-0}
W=/scratch/mforooz/t434/valboard
STORE=/scratch/mforooz/t434/cores
FUSED=$W/cores_late
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
R=cruxvault/results/t434
CEILS=${SWEEP_VALUES:-"inf 1280 640 320 160 80 40 20 10 5"}
# SWEEP_KIND=rho: the values are factors on the fitted shrinkage (no ceiling), folders rho_<v>
KIND=${SWEEP_KIND:-cap}
case "$KIND" in
  rho) FLAG="--cap-override inf --rho-scale" ;;
  w)   FLAG="--cap-override inf --rho-scale" ;;   # w: rho factor 1 is passed below; no ceiling
  *)   FLAG="--cap-override" ;;
esac
echo "=== t434 capsweep $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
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
SE_MAIN='import sys
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
sys.exit(SE.main(sys.argv[1:]))'
fills() {  # link the 2 Average fills of <fill entry> into folder $1
  for t in C34M02 C50M02; do
    [ -s "$FILL/scores/validation_$t.tsv" ] || { echo "fill $t missing in $FILL" >&2; exit 2; }
    ln -sfn "$FILL/scores/validation_$t.tsv" "$1/scores/validation_$t.tsv"
  done
}
case "$MODE" in
  sweep)
    [ -d "$FUSED" ] || { echo "the fused store $FUSED is missing" >&2; exit 2; }
    row=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1, $2, $3}' "$W/entry.tsv")
    read -r TRACK ROWKIND J <<< "$row"
    [ "$ROWKIND" = model ] || { echo "task $TASK: $TRACK is not a model row"; exit 0; }
    PREV=""
    for c in $CEILS; do
      OUT=$SW/${KIND}_$c; S=$OUT/scores/validation_$TRACK.tsv; N=$OUT/raw/$TRACK/$TRACK.npy
      if [ -s "$S" ]; then echo "skip: $TRACK cap $c scored"; PREV=""; continue; fi
      t0=$(date +%s)
      FS=$FUSED
      if [ "$KIND" = w ]; then   # the blend weight sweep: blend this target at weight c, on node-local disk
        FS=$SLURM_TMPDIR/fused_$c
        python -m tools.t434.fusion blend --store "$W/store_view" --run base_mm_nd_trainonly --split val \
          --chroms all --weight "$c" --out "$FS" --targets "$W/targets.tsv" --task-id "$J" \
          --ridge "$FUSED/_ridge/base_mm_nd_trainonly/val"
      fi
      python -m tools.t434.recipe materialize --recipe "$R/recipe/recipe_v1.json" \
        --store "$STORE" --fused-store "$FS" --targets "$W/targets.tsv" --task-id "$J" \
        --truth validation --tables "$TABLES" --avg-ctl "$AVGCTL" \
        --loco-fits "$R/valboard/fits/loco_late.json" $FLAG "$( [ "$KIND" = w ] && echo 1 || echo "$c" )" --chroms all --out "$OUT"
      t1=$(date +%s)
      same=0
      if [ -n "$PREV" ] && [ -s "$PREV" ]; then
        same=$(python - "$PREV" "$N" <<'PY'
import sys
import numpy as np
a = np.load(sys.argv[1], allow_pickle=True)[()]
b = np.load(sys.argv[2], allow_pickle=True)[()]
print(int(set(a) == set(b) and all(np.array_equal(a[c], b[c]) for c in a)))
PY
)
      fi
      mkdir -p "$OUT/scores"
      if [ "$same" = 1 ]; then
        cp "$PS" "$S.tmp" && mv "$S.tmp" "$S"
        echo "TIMING $TRACK cap=$c materialize_s=$((t1 - t0)) score_s=0 identical_to_larger_ceiling=1"
      else
        python - "$OUT" "$TRACK" <<'PY'
import sys
from pathlib import Path
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
out, track = Path(sys.argv[1]), sys.argv[2]
SE.score(out, "validation", track, out / "raw" / track / f"{track}.npy")
PY
        echo "TIMING $TRACK cap=$c materialize_s=$((t1 - t0)) score_s=$(($(date +%s) - t1)) identical_to_larger_ceiling=0"
      fi
      [ -s "$S" ] || { echo "$TRACK cap $c: no score file" >&2; exit 1; }
      [ -n "$PREV" ] && rm -f "$PREV"
      [ "$KIND" = w ] && rm -rf "$FS"
      PREV=$N; PS=$S
    done
    [ -n "$PREV" ] && rm -f "$PREV" ;;
  collect)
    FILL=${4:?fill entry}
    for c in $CEILS; do
      OUT=$SW/${KIND}_$c
      n=$(ls "$OUT"/scores/validation_C*M*.tsv 2>/dev/null | wc -l)
      [ "$n" -ge 43 ] || { echo "cap $c: $n of 43 model scores" >&2; exit 1; }
      fills "$OUT"
      python -c "$SE_MAIN" collect --out "$OUT" --board validation
      echo "collected cap $c: $(sed -n 5p "$OUT/SUMMARY.md")"
    done ;;
  compose)
    FILL=${4:?fill entry}; NAME=${5:?name}; CH=${6:?choice.tsv}
    OUT=$SW/$NAME
    [ ! -e "$OUT" ] || { echo "$OUT exists; pick a fresh name" >&2; exit 2; }
    mkdir -p "$OUT/scores" "$OUT/raw"
    awk -F'\t' 'NR > 1 {print $1, $2}' "$CH" | while read -r t c; do
      [ -s "$SW/cap_$c/scores/validation_$t.tsv" ] || { echo "$t cap $c: no score" >&2; exit 1; }
      ln -s "$SW/cap_$c/scores/validation_$t.tsv" "$OUT/scores/"
      mkdir -p "$OUT/raw/$t"; ln -s "$SW/cap_$c/raw/$t/$t.npy.json" "$OUT/raw/$t/"
    done
    n=$(ls "$OUT"/scores/validation_C*M*.tsv | wc -l)
    [ "$n" = 43 ] || { echo "$n of 43 model scores composed" >&2; exit 1; }
    fills "$OUT"
    python -c "$SE_MAIN" collect --out "$OUT" --board validation
    sed -n 5p "$OUT/SUMMARY.md" ;;
  *) echo "mode must be sweep, collect or compose" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
