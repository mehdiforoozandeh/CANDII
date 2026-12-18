#!/bin/bash
# Job body of the cell-type embedding probe. Runs on Fir from /scratch/mforooz/t434/leads/xcell-embed/code.
#   job.sh smoke                 300-step training with the embedding, the unknown-row copy, three chr21
#                                core predictions of one track (own row, unknown row, the stored baseline
#                                seed 0 again with this kit), and smoke_check.py
#   job.sh derive                the unknown-row copy of the finished full run
#   job.sh predict own|unknown   array task i: core prediction of target i on chr8 and chr21
#   job.sh score                 array task i: score_v.py on targets 11 i .. 11 i + 10
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
KIT=/project/def-maxwl/mforooz/onion_kit/T434LXCELLEMBED
W=/scratch/mforooz/t434/leads/xcell-embed
O=/project/def-maxwl/mforooz/ONION
T13=$O/tables/eic_v1_3
EV=$O/eval/eic_v1_3/evalset.json
CFG=$W/code/config_cell_embedding.json
TG=$W/code/targets.tsv
RUN=$W/runs/base_mm_nd_cellemb/seed0
RUNU=$W/runs/base_mm_nd_cellemb_unknown/seed0
BASE=$O/runs_t434/base_mm_nd_trainonly/seed0
echo "=== t434 xcell-embed $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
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
}
core() {  # core <run dir> <store> <chroms> <task>
  python -m tools.t434.core predict --kit "$KIT" --run "$1" --tables "$T13" --evalset "$EV" \
    --split val --targets "$TG" --task-id "$4" --chroms "$3" --out "$2"
}
case "$MODE" in
  smoke)
    S=$W/smoke; SR=$S/runs/base_mm_nd_cellemb/seed0; SU=$S/runs/base_mm_nd_cellemb_unknown/seed0
    ST=${SMOKE_TASK:?index of the smoke target in targets.tsv}
    kit_env
    mkdir -p "$SR"
    [ -f "$SR/DONE" ] || python tools/minicandi/train.py --config "$CFG" --tables "$T13" --seed 0 --out "$SR" \
      --device cpu --workers $(( ${SLURM_CPUS_PER_TASK:-1} - 1 )) --max-windows 2400
    echo "SMOKE train finished $(date -u)"
    [ -d "$SU" ] || python tools/minicandi/cell_embedding_audit.py derive-unknown --run "$SR" --out "$SU"
    core "$SR" "$S/cores" chr21 "$ST"
    core "$SU" "$S/cores" chr21 "$ST"
    core "$BASE" "$S/cores" chr21 "$ST"
    python "$W/code/smoke_check.py" "$KIT" "$S" "$ST" ;;
  derive)
    kit_env
    [ -f "$RUN/DONE" ] && [ ! -f "$RUN/CAPPED" ] || { echo "the full run is not finished"; exit 1; }
    python tools/minicandi/cell_embedding_audit.py runs --tables "$T13" --evalset "$EV" --run "$RUN" \
      --json "$W/audit_runs.json" || echo "AUDIT reported a problem (see $W/audit_runs.json)"
    [ -d "$RUNU" ] || python tools/minicandi/cell_embedding_audit.py derive-unknown --run "$RUN" --out "$RUNU" ;;
  predict)
    kit_env
    case "${2:?own|unknown}" in own) R=$RUN ;; unknown) R=$RUNU ;; *) exit 2 ;; esac
    [ -f "$R/DONE" ] && [ ! -f "$RUN/CAPPED" ] || { echo "$R is not finished"; exit 1; }
    core "$R" "$W/cores" chr8,chr21 "$TASK" ;;
  score)
    kit_env
    mapfile -t ALL < <(tail -n +2 "$TG" | cut -f1)
    python "$W/code/score_v.py" "$KIT" "$W/score" "${ALL[@]:$((TASK * 11)):11}" ;;
  *) echo "mode must be smoke, derive, predict or score" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
