#!/bin/bash
# t434 holiday blind entries: job body ON FIR (staged at /scratch/mforooz/t434/holiday_blind/jobs;
# submitted only by slurm/t434/submit_holiday_blind.sh). The blind flow of
# cruxvault/results/t434/blind2/blind_job.sh, with Fir paths and one work folder per entry.
#   avgcheck <kit> <blind tables> <config> <blind Average>   role check of the blind Average (the
#            gate of blind2/runall.sh P4, D39) -> $HB/AVGCHECK_OK. Reads no blind track.
#   rundir   <kit> <src runs dir> <blind Average> <out runs dir> <seeds>   per seed: needs DONE and
#            ckpt.pt in the source; the frozen tools/t399/blind_run_dir.py (weights unchanged)
#   entry    <kit> <work dir>      array task i = target row i: render and score on MOESM2 and MOESM4
#   multi    <n> <n targets> <job script> <args>   array task i = targets i*n .. i*n+n-1 of the script
#   tidy     <kit> <work dir> <run copies> <core store>   removes temporary files of failed tasks
#   collect  <kit> <work dir>      both board files and board_stats.tsv; refuses a partial board
# entry and collect read blind data: each first runs `core check-look --look $LOOK`.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}; KIT=${2:?kit}
TASK=${SLURM_ARRAY_TASK_ID:-0}
if [ "$MODE" = multi ]; then   # multi <n> <n targets> <job script> <args...>: array task i runs the
  # wrapped script for targets i*n .. i*n+n-1, one after another (Fir caps queued tasks per user,
  # so one array task carries several targets). A failed target does not stop the others.
  N=$2; NT=$3; shift 3; rc=0
  echo "READS: TABLES=${TABLES:-unset} AVERAGE=${AVERAGE:-unset (the blend step reads none)} STATS_TABLES=${STATS_TABLES:-unset} LOOK=${LOOK:-unset} args: $*"
  for i in $(seq 0 $((N - 1))); do
    t=$((TASK * N + i)); [ "$t" -lt "$NT" ] || break
    echo "=== multi: target $t $(date -u)"
    SLURM_ARRAY_TASK_ID=$t bash "$@" || { echo "MULTI: target $t FAILED"; rc=1; }
  done
  exit $rc
fi
HB=/scratch/mforooz/t434/holiday_blind
SCORER=/scratch/mforooz/t399/entry/code
RECIPE=cruxvault/results/t434/recipe/recipe_v2.json
echo "=== t434 holiday blind $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
kit_env() {            # as slurm/t434/core_job.sh kit_env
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
scorer_env() {         # as slurm/t434/finalboard_job.sh scorer_env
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
case "$MODE" in
  avgcheck)
    TB=${3:?blind tables}; CFG=${4:?config}; BAVG=${5:?blind average}
    if [ -e "$HB/AVGCHECK_OK" ]; then echo "skip: $HB/AVGCHECK_OK exists"; exit 0; fi
    [ -s "$BAVG" ] || { echo "no blind Average $BAVG" >&2; exit 1; }
    kit_env
    python "$KIT/tools/t406/final_average.py" check --tables "$TB" --config "$CFG" --mode blind \
      --average "$BAVG" --out "$HB/rolecheck_blindavg.tsv" --kit "$KIT"
    # every summed-but-unexpected row must be a one-for-one swap inside one experiment (D39)
    awk -F'\t' 'NR>1 && $3+0 > 0 {
           n = split($4, u, ","); m = split($6, e, ",")
           for (i = 1; i <= n; i++) {
             split(u[i], a, "."); ok = 0
             for (j = 1; j <= m; j++) { split(e[j], b, "."); if (a[1] == b[1]) ok = 1 }
             if (!ok) { print "track " $1 ": " u[i] " was summed and is not a swap of any row this track expects"; bad++ }
           }
         }
         END{ exit (bad == 0) ? 0 : 1 }' "$HB/rolecheck_blindavg.tsv" \
      || { echo "STOP: the blind Average fails the blind role check" >&2; exit 1; }
    date -u > "$HB/AVGCHECK_OK" ;;
  rundir)
    SRC=${3:?src runs dir}; BAVG=${4:?blind average}; OUT=${5:?out runs dir}; SEEDS=${6:?seeds}
    [ -e "$HB/AVGCHECK_OK" ] || { echo "no $HB/AVGCHECK_OK: the blind Average is not checked" >&2; exit 1; }
    for s in ${SEEDS//,/ }; do
      [ -e "$SRC/seed$s/DONE" ] && [ -s "$SRC/seed$s/ckpt.pt" ] \
        || { echo "training $SRC/seed$s has no DONE: no blind entry" >&2; exit 1; }
    done
    kit_env
    for s in ${SEEDS//,/ }; do
      if [ -s "$OUT/seed$s/SOURCE.md" ]; then echo "skip: $OUT/seed$s exists"; continue; fi
      for x in "$OUT/seed$s" "$OUT/seed$s.tmp"; do   # an unfinished copy of an earlier job
        [ ! -e "$x" ] || mv "$x" "$x.partial.$SLURM_JOB_ID"
      done
      mkdir -p "$OUT"
      python "$SCORER/tools/t399/blind_run_dir.py" --src "$SRC/seed$s" --average "$BAVG" --out "$OUT/seed$s"
      for f in "$SRC/seed$s"/*.json "$SRC/seed$s"/*.tsv; do   # small files a loader may read
        [ -f "$f" ] && [ ! -e "$OUT/seed$s/$(basename "$f")" ] && [ "$(stat -c %s "$f")" -lt 5000000 ] \
          && cp "$f" "$OUT/seed$s/" || true
      done
      cat "$OUT/seed$s/SOURCE.md"
    done ;;
  entry|collect)
    W=${3:?work dir}; OUT=$W/entry; TG=$W/targets.tsv
    : "${LOOK:?LOOK must name the registered look}"
    scorer_env
    python -m tools.t434.core check-look --look "$LOOK"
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
    if [ "$MODE" = entry ]; then
      TRACK=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$TG")
      [ -n "$TRACK" ] || { echo "task $TASK: no row in $TG"; exit 0; }
      for truth in moesm2 moesm4; do
        raw=$W/render_$truth/raw/$TRACK/$TRACK.npy
        t0=$(date +%s)
        if [ ! -s "$raw" ]; then
          python -m tools.t434.recipe materialize --recipe "$RECIPE" --store "$W/store_view" \
            --fused-store "$W/cores_late" --targets "$TG" --task-id "$TASK" --truth "$truth" \
            --avg-ctl "${AVGCTL:?AVGCTL}" --chroms all --out "$W/render_$truth"
        fi
        t1=$(date +%s)
        [ -s "$OUT/scores/${truth}_$TRACK.tsv" ] \
          || python "$HB/jobs/holiday_blind_scorer.py" score "$OUT" "$truth" "$TRACK" "$raw"
        echo "TIMING $truth materialize_s=$((t1 - t0)) score_s=$(($(date +%s) - t1))"
      done
      echo "blind entry scored $TRACK"
    else
      NT=$(($(wc -l < "$TG") - 1))
      n=$(ls "$OUT"/scores/moesm[24]_C*M*.tsv 2>/dev/null | wc -l)
      echo "scores: $n of $((2 * NT))"
      [ "$n" -eq $((2 * NT)) ] || { echo "refused: no partial board is written" >&2; exit 1; }
      python "$HB/jobs/holiday_blind_scorer.py" collect "$OUT" "$SCORER"
      awk -F'\t' 'NR == 1 || $2 == "all_published"' "$OUT/board_stats.tsv"
    fi ;;
  tidy)   # afterany the last step: leftovers of failed tasks only; no result is removed
    W=${3:?work dir}; RUNS=${4:?run copies}; CORES=${5:?core store}
    find "$W" "$CORES" -type f \( -name '*.tmp.npy' -o -name '*.tmp' -o -name '*.part' \) -print -delete 2>/dev/null | wc -l
    for d in "$RUNS"/seed*.partial.* "$RUNS"/seed*.tmp; do [ -d "$d" ] && rm -rf "$d" && echo "removed $d"; done
    echo "files: $(find "$W" "$RUNS" "$CORES" -type f | wc -l)" ;;
  *) echo "mode must be avgcheck, rundir, entry or collect" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
