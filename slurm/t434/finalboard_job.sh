#!/bin/bash
# t434 FINAL validation-board job body: recipe v2 on the final train-only models (tables
# eic_v1_7_acc34of34). Runs ON Fir; submitted only by slurm/t434/submit_finalboard.sh, which copies
# this file to /scratch/mforooz/t434/final/jobs (Fir /project is at its file limit, so no new kit).
# The python code is the frozen kit's (T434AUDITFIX: tools/t434/core.py, recipe.py and the frozen
# scorer path are the branch's, checked by md5 on 2026-12-21). Every path is an argument: this
# body holds no table, store or run name. It replaces cruxvault/results/t434/valboard/
# valboard_job.sh, which hard-codes tables eic_v1_3, recipe v1 and its leave-one-cell-out fits.
#
#   finalboard_job.sh core <kit> <run dir> <targets.tsv> <store> <tables> <evalset>
#       array task i = row i of targets.tsv: `tools.t434.core predict --split val --chroms all`
#       (the command of slurm/t434/core_job.sh predict). The call is tried up to 3 times, 90 s
#       apart: a finished chromosome is never recomputed, so a retry only adds what is missing.
#       $CORE_STRIDE (t434 gz2): the tiling stride in bins, for a model with a longer context
#       (default: core.py's 512).
#   finalboard_job.sh entry <kit> <entry dir> <store view> <fused store> <targets.tsv> <tables> \
#                           <avg control h5> <recipe sha256>
#       array task i = row i of targets.tsv: `recipe materialize --truth validation` of
#       cruxvault/results/t434/recipe/recipe_v2.json (refused unless its sha256 is the one given)
#       on the fused genome-wide core, then the frozen scorer's score_entry.score on the validation
#       board -> <entry>/raw/<track>/<track>.npy, <entry>/scores/validation_<track>.tsv.
#       Recipe v2 fits nothing, so there is no fits argument. A scored track is skipped.
#   finalboard_job.sh collect <kit> <entry dir> <n tracks>
#       refuses unless <entry>/scores holds exactly <n tracks> score files (a partial board counts
#       every missing experiment as the worst rank, so it is never written); then
#       score_entry collect --board validation -> <entry>/board_validation.tsv, SUMMARY.md
#   finalboard_job.sh avgctl <kit> <tables> <targets.tsv> <out h5>
#       the class-average training control of <tables>, with per-cell sums for the cells of the
#       targets: `tools.t406.pconv avgctl`, the command that built /scratch/mforooz/t406/F3/
#       avg_control.h5 on tables eic_v1_3 (cruxvault/results/t406/pconv/job.sh avgctl). Training
#       controls only; no scored experiment is read. Skipped when <out> exists.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode core|entry|entries|collect|collects|avgctl|nnridge}
KIT=${2:?kit}
TASK=${SLURM_ARRAY_TASK_ID:-0}
RECIPE=cruxvault/results/t434/recipe/recipe_v2.json
echo "=== t434 final board $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
scorer_env() {         # as valboard_job.sh scorer_env: python 3.11 scipy-stack, h5py; no torch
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
kit_env() {            # as slurm/t434/core_job.sh kit_env: the venv is on node-local disk
  set +u; module load python/3.10.13; set -u
  virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
  source "$SLURM_TMPDIR/venv_kit/bin/activate"
  pip install -q --no-index --upgrade pip
  pip install -q --no-index -r "$KIT/requirements-fir.txt"
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
  cd "$KIT"
  source "$KIT/slurm/_kit_pin.sh"
  export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
}
SE_MAIN='import sys
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
sys.exit(SE.main(sys.argv[1:]))'
case "$MODE" in
  core)
    RUN=${3:?run dir}; TG=${4:?targets}; STORE=${5:?store}; TABLES=${6:?tables}; EV=${7:?evalset}
    [ -e "$RUN/DONE" ] && [ -s "$RUN/ckpt.pt" ] || { echo "$RUN: no DONE or no ckpt.pt (training not finished)" >&2; exit 2; }
    kit_env
    ok=0
    for try in 1 2 3; do
      if python -m tools.t434.core predict --kit "$KIT" --run "$RUN" --tables "$TABLES" \
           --evalset "$EV" --split val --targets "$TG" --task-id "$TASK" --chroms "${CORE_CHROMS:-all}" \
           ${CORE_STRIDE:+--stride-bins "$CORE_STRIDE"} --out "$STORE"; then ok=1; break; fi
      echo "core predict try $try failed $(date -u)"
      [ "$try" = 3 ] || sleep 90
    done
    [ "$ok" = 1 ] || { echo "core predict failed 3 times" >&2; exit 1; } ;;
  entry)
    OUT=${3:?entry dir}; VIEW=${4:?store view}; FUSED=${5:?fused store}; TG=${6:?targets}
    TABLES=${7:?tables}; AVGCTL=${8:?avg control}; WANT=${9:?recipe sha256}
    scorer_env
    got=$(sha256sum "$RECIPE" | cut -d' ' -f1)
    [ "$got" = "$WANT" ] || { echo "$KIT/$RECIPE sha256 $got is not $WANT" >&2; exit 2; }
    TRACK=$(awk -F'\t' -v i="$TASK" 'NR == 1 {for (k = 1; k <= NF; k++) if ($k == "track") c = k}
                                     NR == i + 2 {print $c}' "$TG")
    [ -n "$TRACK" ] || { echo "task $TASK: no row in $TG"; exit 0; }
    if [ -s "$OUT/scores/validation_$TRACK.tsv" ]; then echo "skip: $TRACK scored"; exit 0; fi
    t0=$(date +%s)
    python -m tools.t434.recipe materialize --recipe "$RECIPE" \
      --store "$VIEW" --fused-store "$FUSED" --targets "$TG" --task-id "$TASK" \
      --truth validation --tables "$TABLES" --avg-ctl "$AVGCTL" --chroms all --out "$OUT"
    t1=$(date +%s)
    python - "$OUT" "$TRACK" <<'PY'
import sys
from pathlib import Path
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
out, track = Path(sys.argv[1]), sys.argv[2]
SE.score(out, "validation", track, out / "raw" / track / f"{track}.npy")
PY
    echo "TIMING materialize_s=$((t1 - t0)) score_s=$(($(date +%s) - t1))"
    echo "final board entry scored $TRACK" ;;
  collect)
    OUT=${3:?entry dir}; NT=${4:?n tracks}
    scorer_env
    n=$(ls "$OUT"/scores/validation_C*M*.tsv 2>/dev/null | wc -l)
    echo "scores: $n of $NT"
    [ "$n" -eq "$NT" ] || { echo "refused: $n of $NT tracks scored; no partial board is written" >&2; exit 1; }
    python -c "$SE_MAIN" collect --out "$OUT" --board validation
    awk -F'\t' 'NR == 1 || /leaderboard_position/' "$OUT/board_validation.tsv" | head -5 ;;
  avgctl)
    TABLES=${3:?tables}; TG=${4:?targets}; OUT=${5:?out h5}
    if [ -s "$OUT" ] && [ -s "${OUT%.h5}.controls.tsv" ]; then echo "skip: $OUT exists"; exit 0; fi
    scorer_env
    CELLS=$(awk -F'\t' 'NR == 1 {for (k = 1; k <= NF; k++) if ($k == "track") c = k} NR > 1 {print substr($c, 1, 3)}' "$TG" | sort -u | paste -sd, -)
    echo "cells: $CELLS"
    python -m tools.t406.pconv avgctl --tables "$TABLES" --cells "$CELLS" --out "$OUT" ;;
  nnridge)   # <kit> <nn_ridge.py> <targets> <tables> <average h5> <out>: the all-cell ridge with no
             # nearest-cell predictor (tools/t434/nn_ridge.py, mode all), genome-wide, no library
             # dropped (the new tables rebuilt the library that the proxy dropped). The blend reads
             # <ridge>/pred/full, so that name links to the set this mode writes.
    NNPY=${3:?nn_ridge.py}; TG=${4:?targets}; TABLES=${5:?tables}; AVERAGE=${6:?average}; OUT=${7:?out}
    scorer_env
    python "$NNPY" --mode all --targets "$TG" --task-id "$TASK" --tables "$TABLES/measurements.tsv" \
      --average "$AVERAGE" --chroms all --drop "" --out "$OUT"
    ln -sfn same_cell_average "$OUT/pred/full" ;;
  entries)   # <kit> <board root> <sources csv> <targets> <tables> <avg control> <recipe sha256>
             # (t434 holiday) array task i = row i of the targets: for every source (seed<k>,
             # ens_arithmetic) and both modes it renders and scores the track as the `entry` mode
             # does. The recipe is recipe v2 unchanged; a mode is a store view made by the submitter:
             #   <root>/view/<source>_alone/<recipe run>/ens_arithmetic -> the source's cores
             #   <root>/view/<source>_blend/<recipe run>/ens_arithmetic -> the source's blended cores
             # -> <root>/entry/<source>_<mode>/{raw,scores}. A scored track is skipped; a failed
             # (source, mode) does not stop the others; the task fails at the end if any failed.
             # ENTRY_CHROMS (default all) and ENTRY_SCORE=0 (render only) serve the smoke.
    ROOT=${3:?board root}; SRCS=${4:?sources}; TG=${5:?targets}; TABLES=${6:?tables}
    AVGCTL=${7:?avg control}; WANT=${8:?recipe sha256}
    scorer_env
    got=$(sha256sum "$RECIPE" | cut -d' ' -f1)
    [ "$got" = "$WANT" ] || { echo "$KIT/$RECIPE sha256 $got is not $WANT" >&2; exit 2; }
    TRACK=$(awk -F'\t' -v i="$TASK" 'NR == 1 {for (k = 1; k <= NF; k++) if ($k == "track") c = k}
                                     NR == i + 2 {print $c}' "$TG")
    [ -n "$TRACK" ] || { echo "task $TASK: no row in $TG"; exit 0; }
    bad=0
    for src in ${SRCS//,/ }; do for mode in alone blend; do
      V=$ROOT/view/${src}_$mode; OUT=$ROOT/entry/${src}_$mode
      if [ -s "$OUT/board_validation.tsv" ] || [ -s "$OUT/scores/validation_$TRACK.tsv" ]; then echo "skip: $src $mode $TRACK scored"; continue; fi
      t0=$(date +%s)
      if python -m tools.t434.recipe materialize --recipe "$RECIPE" \
           --store "$V" --fused-store "$V" --targets "$TG" --task-id "$TASK" \
           --truth validation --tables "$TABLES" --avg-ctl "$AVGCTL" --chroms "${ENTRY_CHROMS:-all}" --out "$OUT" \
         && { [ "${ENTRY_SCORE:-1}" != 1 ] || python - "$OUT" "$TRACK" <<'PY'
import sys
from pathlib import Path
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
out, track = Path(sys.argv[1]), sys.argv[2]
SE.score(out, "validation", track, out / "raw" / track / f"{track}.npy")
PY
            }; then echo "entries: $src $mode $TRACK ok in $(($(date +%s) - t0)) s"
        # ENTRY_KEEP_RAW=0: the rendered track (one large npy) goes once its score file exists;
        # its json (recipe, core, processing) stays
        if [ "${ENTRY_KEEP_RAW:-1}" != 1 ] && [ -s "$OUT/scores/validation_$TRACK.tsv" ]; then rm -f "$OUT/raw/$TRACK/$TRACK.npy"; fi
      else echo "entries: $src $mode $TRACK FAILED" >&2; bad=$((bad + 1)); fi
    done; done
    [ "$bad" = 0 ] || { echo "entries: $bad (source, mode) failed for $TRACK" >&2; exit 1; } ;;
  collects)  # <kit> <board root> <n tracks>: `collect` for every <root>/entry/<name>; an entry with
             # fewer than <n tracks> scores is refused and named; -> <root>/BOARDS.tsv (entry, scores,
             # board file), written even when an entry is refused. Fails if any entry was refused.
    ROOT=${3:?board root}; NT=${4:?n tracks}
    scorer_env
    bad=0; : > "$ROOT/BOARDS.tsv.tmp"
    for OUT in "$ROOT"/entry/*/; do
      OUT=${OUT%/}; n=$(ls "$OUT"/scores/validation_C*M*.tsv 2>/dev/null | wc -l)
      if [ -s "$OUT/board_validation.tsv" ] && [ -s "$OUT/entry_files.tar" ]; then   # packed by an earlier pass
        printf '%s\t%s\t%s\n' "$(basename "$OUT")" "$NT" "$OUT/board_validation.tsv" >> "$ROOT/BOARDS.tsv.tmp"
      elif [ "$n" -eq "$NT" ] && python -c "$SE_MAIN" collect --out "$OUT" --board validation \
           && [ -s "$OUT/board_validation.tsv" ]; then
        printf '%s\t%s\t%s\n' "$(basename "$OUT")" "$n" "$OUT/board_validation.tsv" >> "$ROOT/BOARDS.tsv.tmp"
        # COLLECT_PACK=1 (file-count quota): the per-track score files and rendering records of a
        # collected entry go into one tar, verified by its listing before the files are removed
        if [ "${COLLECT_PACK:-0}" = 1 ]; then
          tar -cf "$OUT/entry_files.tar.tmp" -C "$OUT" scores raw \
            && [ "$(tar -tf "$OUT/entry_files.tar.tmp" | grep -c 'scores/validation_C.*M.*\.tsv$')" -eq "$NT" ] \
            && mv "$OUT/entry_files.tar.tmp" "$OUT/entry_files.tar" && rm -rf "$OUT/scores" "$OUT/raw"
        fi
      else
        printf '%s\t%s\t%s\n' "$(basename "$OUT")" "$n" "REFUSED" >> "$ROOT/BOARDS.tsv.tmp"; bad=$((bad + 1))
      fi
    done
    mv "$ROOT/BOARDS.tsv.tmp" "$ROOT/BOARDS.tsv"; cat "$ROOT/BOARDS.tsv"
    # every entry collected: the blended cores can be rebuilt from the cores and the ridge
    if [ "$bad" = 0 ] && [ "${COLLECT_PACK:-0}" = 1 ] && [ -d "$ROOT/fused" ]; then
      find "$ROOT/fused" -mindepth 1 -maxdepth 1 ! -name _ridge -exec rm -rf {} +
      echo "removed the blended cores under $ROOT/fused"
    fi
    [ "$bad" = 0 ] || { echo "collects: $bad entries refused or failed" >&2; exit 1; } ;;
  *) echo "mode must be core, entry, entries, collect, collects, avgctl or nnridge" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
