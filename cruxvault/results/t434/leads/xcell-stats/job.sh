#!/bin/bash
# Job body of the cross-cell statistics lead. Runs on Fir from /scratch/mforooz/t434/leads/xcell-stats/code.
#   job.sh build <per> <out dir> [chroms]   array task i: the statistics files of assays i*per .. (cross_stats.py build)
#   job.sh smoke <meanstd|medianiqr> <target index> [windows]   200-step training of one variant, a chr21 core of one track,
#                                           smoke_check.py (the mean+std task also runs the dataset check
#                                           and predicts the stored baseline seed 0 with this kit)
#   job.sh predict <meanstd|medianiqr> <per>   array task i: cores of targets i*per .. on chr8 and chr21
#   job.sh score <per>                      array task i: score_v.py on targets i*per ..
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
KIT=/project/def-maxwl/mforooz/onion_kit/T434LXCELLSTATS
W=/scratch/mforooz/t434/leads/xcell-stats
O=/project/def-maxwl/mforooz/ONION
T13=$O/tables/eic_v1_3
EV=$O/eval/eic_v1_3/evalset.json
AVG=/scratch/mforooz/t434/aux/eic_v1_3_nd_average.h5
TG=$W/code/targets.tsv
BASE=$O/runs_t434/base_mm_nd_trainonly/seed0
echo "=== t434 xcell-stats $* job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
T0=$(date +%s)
kit_env() {
  set +u; module load python/3.10.13; set -u
  virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
  source "$SLURM_TMPDIR/venv_kit/bin/activate"
  pip install -q --no-index --upgrade pip
  pip install -q --no-index -r "$KIT/requirements-fir.txt"
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
  cd "$KIT"
  source "$KIT/slurm/_kit_pin.sh"
  export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
  echo "TIMING env s=$(($(date +%s) - T0))"
}
core() {  # core <run dir> <store> <chroms> <task>
  python -m tools.t434.core predict --kit "$KIT" --run "$1" --tables "$T13" --evalset "$EV" \
    --split val --targets "$TG" --task-id "$4" --chroms "$3" --out "$2"
}
case "$MODE" in
  build)
    PER=${2:?per}; OUT=${3:?out dir}; CH=${4:-}
    kit_env
    python tools/minicandi/cross_stats.py build --reference "$AVG" --tables "$T13" --out "$OUT" \
      --task "$TASK" --per "$PER" ${CH:+--chroms "$CH"} ;;
  smoke)
    V=${2:?variant}; S=$W/smoke; SR=$S/runs/base_mm_nd_xstats_$V/seed0
    ST=${3:?index of the smoke target in targets.tsv}; NW=${4:-1600}
    kit_env
    mkdir -p "$SR"
    if [ "$V" = meanstd ]; then
      python tools/minicandi/cross_stats.py check --config "$W/code/config_meanstd.json" \
        --tables "$T13" --out "$S/dataset_check.json" --windows 6
      python "$W/code/smoke_check.py" timing "$KIT" "$S"
      echo "TIMING check s=$(($(date +%s) - T0))"
    fi
    [ -f "$SR/DONE" ] || python tools/minicandi/train.py --config "$W/code/config_$V.json" --tables "$T13" \
      --seed 0 --out "$SR" --device cpu --workers $(( ${SLURM_CPUS_PER_TASK:-1} - 1 )) --max-windows "$NW"
    echo "TIMING train s=$(($(date +%s) - T0))"
    core "$SR" "$S/cores" chr21 "$ST"
    [ "$V" != meanstd ] || core "$BASE" "$S/cores" chr21 "$ST"
    python "$W/code/smoke_check.py" run "$KIT" "$S" "$ST" "$V" ;;
  predict)
    V=${2:?variant}; PER=${3:?per}
    R=$W/runs/base_mm_nd_xstats_$V/seed0
    [ -f "$R/DONE" ] && [ ! -f "$R/CAPPED" ] || { echo "$R is not finished"; exit 1; }
    kit_env
    n=$(($(wc -l < "$TG") - 1))
    for i in $(seq $((TASK * PER)) $((TASK * PER + PER - 1))); do
      [ "$i" -lt "$n" ] || continue
      core "$R" "$W/cores" chr8,chr21 "$i"
      echo "TIMING target $i s=$(($(date +%s) - T0))"
    done ;;
  score)
    PER=${2:?per}
    kit_env
    mapfile -t ALL < <(tail -n +2 "$TG" | cut -f1)
    python "$W/code/score_v.py" "$KIT" "$W/score" "${ALL[@]:$((TASK * PER)):$PER}" ;;
  scoretest)   # the scorer on the three baseline seeds only, two experiments (a test of the script)
    kit_env
    mapfile -t ALL < <(tail -n +2 "$TG" | cut -f1)
    XS_ALLOW_BASE_ONLY=1 python "$W/code/score_v.py" "$KIT" "$W/score_test" "${ALL[@]:0:1}" "${ALL[@]:20:1}" ;;
  *) echo "mode must be build, smoke, predict or score" >&2; exit 2 ;;
esac
echo "=== done $(date -u) total s=$(($(date +%s) - T0))"
