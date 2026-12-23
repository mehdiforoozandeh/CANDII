#!/bin/bash
# t434 C8 core job body. Runs ON the cluster from a frozen kit; submitted only by
# slurm/t434/submit_core.sh (plan interface I2: tools/t434/core.py).
#
#   core_job.sh predict <kit> <run dir> <split> <chroms> <targets.tsv> <store> <tables> <evalset> \
#               [<freeze> <look>]
#       array task i (0 when not an array): `core predict` of the i-th target. A blind split needs
#       <freeze> and <look>; core.py refuses it again before any read.
#       If $STATS_TABLES is set, `core predict` gets `--stats-tables $STATS_TABLES` (the class-typical
#       C' source; unset = --tables). C23, D29.
#       If $CHECK_COUNTS names a direct count prediction (an h5 with groups mu/<chrom>, n/<chrom>
#       of the same run, track and request), the job then compares it with the core it just wrote
#       through mu == render(core * T * d / G_BP) (cruxvault/results/t434/valpilot/check_counts.py)
#       and writes $CHECK_OUT.
#   core_job.sh mean <kit> <store> <run name> <seeds> <split> <rule>
#       `core mean` (arithmetic or geometric) over the seeds' finished tracks.
#   core_job.sh progress <log>
#       sleeps 25 min, then prints the log's per-chromosome lines; fails on a Traceback or when the
#       log holds no `[t434.core` line.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
echo "=== t434 C8 core $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
kit_env() {            # as slurm/t434/proxy_job.sh kit_env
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
case "$MODE" in
  predict)
    KIT=${2:?kit}; RUN=${3:?run dir}; SPLIT=${4:?split}; CHROMS=${5:?chroms}; TG=${6:?targets}
    STORE=${7:?store}; TABLES=${8:?tables}; EV=${9:?evalset}
    BL=()
    if [ "$SPLIT" = blind ]; then
      BL=(--allow-blind --freeze "${10:?freeze}" --look "${11:?look}")
    fi
    kit_env
    python -m tools.t434.core predict --kit "$KIT" --run "$RUN" --tables "$TABLES" \
      --evalset "$EV" --split "$SPLIT" --targets "$TG" --task-id "$TASK" --chroms "$CHROMS" \
      --out "$STORE" ${STATS_TABLES:+--stats-tables "$STATS_TABLES"} ${CORE_STRIDE:+--stride-bins "$CORE_STRIDE"} "${BL[@]}"
    if [ -n "${CHECK_COUNTS:-}" ]; then
      TRACK=$(awk -F'\t' -v i="$TASK" 'NR==1{for(k=1;k<=NF;k++) if($k=="track") c=k} NR==i+2{print $c}' "$TG")
      python cruxvault/results/t434/valpilot/check_counts.py --kit "$KIT" --run "$RUN" \
        --core "$STORE/$(basename "$(dirname "$RUN")")/$(basename "$RUN")/$SPLIT/$TRACK.h5" \
        --counts "$CHECK_COUNTS" --chroms "$CHROMS" --out "${CHECK_OUT:?CHECK_OUT}"
    fi ;;
  mean)
    KIT=${2:?kit}; STORE=${3:?store}; RUNNAME=${4:?run}; SEEDS=${5:?seeds}; SPLIT=${6:?split}
    RULE=${7:?rule}
    kit_env
    python -m tools.t434.core mean --store "$STORE" --run "$RUNNAME" --seeds "$SEEDS" \
      --split "$SPLIT" --rule "$RULE" ;;
  progress)
    F=${2:?log}
    sleep 1500
    n=$(grep -c -- " bins in " "$F" 2>/dev/null || true)
    echo "PROGRESS $F: ${n:-0} per-chromosome lines $(date -u)"
    grep -- "^\[t434.core" "$F" 2>/dev/null | tail -3 || true
    if grep -q Traceback "$F" 2>/dev/null; then echo "Traceback in $F"; exit 1; fi
    grep -q -- "^\[t434.core" "$F" 2>/dev/null ;;
  *) echo "mode must be predict, mean or progress" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
