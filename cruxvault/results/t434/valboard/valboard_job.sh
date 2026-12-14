#!/bin/bash
# t434 C22 validation-board job body. Runs ON Fir from a frozen kit (T434C22b); submitted only by
# slurm/t434/submit_valboard.sh.
#
#   valboard_job.sh entry <kit> <entry dir>    array task i = row i of $W/entry.tsv (45 rows):
#       kind model    `recipe materialize --truth validation` of recipe v1 on the fused genome-wide
#                     core (LOCO ceiling and rho: valboard/fits/loco_late.json), then the frozen
#                     scorer's score_entry.score on the validation board
#                     -> <entry>/raw/<track>/<track>.npy, <entry>/scores/validation_<track>.tsv
#       kind average  the round-1 Average of the track (score_entry average): C34M02, C50M02 have
#                     no target row in tables eic_v1_3, so no core (valboard/DECISIONS.md)
#       A track whose score file exists is skipped.
#   valboard_job.sh collect <kit> <entry dir>  score_entry collect --board validation on the 45
#       scores, then on the 43 model scores alone (<entry>_43: the 2 fills unscored, worst rule), then on the
#       earlier 1-of-11 entry with the same 2 Average fills ($W/earlier_avgfill)
#   valboard_job.sh progress <log> <pattern> <min>  sleeps 25 min; fails on a Traceback or when
#       the log holds fewer than <min> lines with <pattern>
# Scorer env only (python 3.11 scipy-stack, h5py, the frozen scorer of /scratch/mforooz/t399/entry/code).
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
W=/scratch/mforooz/t434/valboard
STORE=/scratch/mforooz/t434/cores
FUSED=$W/cores_late
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
EARLIER=/scratch/mforooz/eicx/val/rcp_s0_depthcap   # the t390 1-of-11 entry (45 score files)
R=cruxvault/results/t434
echo "=== t434 C22 valboard $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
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
# score_entry.main of the frozen scorer (tools.t406.conversion.frozen: the scorer of the t406 entries)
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
    if [ -s "$OUT/scores/validation_$TRACK.tsv" ]; then echo "skip: $TRACK scored"; exit 0; fi
    t0=$(date +%s)
    case "$KIND" in
      model)
        python -m tools.t434.recipe materialize --recipe "$R/recipe/recipe_v1.json" \
          --store "$STORE" --fused-store "$FUSED" --targets "$W/targets.tsv" --task-id "$J" \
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
      average)
        python -c "$SE_MAIN" average --track "$TRACK" --out "$OUT"
        echo "TIMING average_s=$(($(date +%s) - t0))" ;;
      *) echo "kind $KIND unknown" >&2; exit 2 ;;
    esac ;;
  collect)
    KIT=${2:?kit}; OUT=${3:?entry dir}
    scorer_env
    n=$(ls "$OUT"/scores/validation_C*M*.tsv 2>/dev/null | wc -l)
    echo "scores: $n of 45"
    python -c "$SE_MAIN" collect --out "$OUT" --board validation
    O43=${OUT%/}_43
    rm -rf "$O43"; mkdir -p "$O43/scores"
    awk -F'\t' 'NR > 1 && $2 == "model" {print $1}' "$W/entry.tsv" | while read -r t; do
      if [ -s "$OUT/scores/validation_$t.tsv" ]; then ln -s "$OUT/scores/validation_$t.tsv" "$O43/scores/"; fi
    done
    python -c "$SE_MAIN" collect --out "$O43" --board validation
    # the earlier 1-of-11 entry (t390 rcp_s0_depthcap) with the same 2 Average fills: its own 43
    # model scores plus this board's Average scores of C34M02 and C50M02 (no new scoring)
    EA=$W/earlier_avgfill
    rm -rf "$EA"; mkdir -p "$EA/scores"
    for f in "$EARLIER"/scores/validation_C*M*.tsv; do
      t=$(basename "$f" .tsv); t=${t#validation_}
      case "$t" in C34M02|C50M02) ;; *) ln -s "$f" "$EA/scores/" ;; esac
    done
    for t in C34M02 C50M02; do
      if [ -s "$OUT/scores/validation_$t.tsv" ]; then ln -s "$OUT/scores/validation_$t.tsv" "$EA/scores/"; fi
    done
    python -c "$SE_MAIN" collect --out "$EA" --board validation ;;
  progress)
    F=${2:?log}; PAT=${3:?pattern}; MIN=${4:?min lines}
    sleep 1500
    n=$(grep -c -- "$PAT" "$F" 2>/dev/null || true)
    echo "PROGRESS $F: ${n:-0} lines with '$PAT' (need $MIN) $(date -u)"
    if grep -q Traceback "$F" 2>/dev/null; then echo "Traceback in $F"; exit 1; fi
    [ "${n:-0}" -ge "$MIN" ] ;;
  *) echo "mode must be entry, collect or progress" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
