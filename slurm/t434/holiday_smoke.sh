#!/bin/bash
# t434 holiday: the health smoke of one variant, or of the scoring steps behind the cores. Runs ON
# Fir from the holiday kit; submitted only by slurm/t434/submit_holiday.sh smoke. One job runs the
# SAME job bodies the holiday chain runs, one after the other, each in its own shell:
#
#   holiday_smoke.sh variant <kit> <variant> <smoke root> <tables> <evalset> <targets> <avg control> \
#                    <recipe sha256> <ridge dir>
#       1 train.sh, train-only config, seed 0, stopped at 800 windows (--max-windows)
#       2 train.sh again to 1,600 windows: the resume from ckpt.pt + train_state.pt
#       3 train.sh, train-plus-validation config, 400 windows
#       4 finalboard_job.sh core, targets 0 (ChIP-seq) and 1 (DNase-seq), chr21
#       5 core_job.sh mean (seed 0)            6 fusion_job.sh STEPS=blend, chr21, the final ridge
#       7 finalboard_job.sh entries, chr21, render only (the frozen scorer needs every chromosome)
#       8 predict.sh, one request of board (4) (ONION_SHARD=0/1694), ONION_REQUIRE_DONE=1
#       9 checks: run.json 200 steps and 1,600 windows; covariates.check_vocab; files present
#     -> <smoke root>/<variant>/SMOKE_OK
#   holiday_smoke.sh down <kit> <smoke root> <final cores of one seed> <tables> <targets> \
#                    <avg control> <recipe sha256> <ridge dir>
#       whole genome, two targets, on the FINAL model's finished cores (links): mean, blend, entries
#       with the frozen scorer (model alone and blend), collects with 2 tracks.
#     -> <smoke root>/down/SMOKE_OK
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode variant|down}; KIT=${2:?kit}
J=$KIT/slurm
RR=base_mm_nd_trainonly   # the recipe's model_run name (store views)
export ONION_RETRY_OF=smoke   # train.sh never resubmits itself
step() { echo; echo "##### SMOKE STEP $* $(date -u)"; }
views() {  # views <board root> <cores of the run> <run name> <sources...>
  local B=$1 C=$2 RN=$3 s; shift 3
  for s in "$@"; do
    mkdir -p "$B/view/${s}_alone/$RR" "$B/view/${s}_blend/$RR"
    mkdir -p "$B/score_cache" "$B/entry/${s}_alone" "$B/entry/${s}_blend"
    ln -sfn "$B/score_cache" "$B/entry/${s}_alone/score_cache"; ln -sfn "$B/score_cache" "$B/entry/${s}_blend/score_cache"
    ln -sfn "$C/$s" "$B/view/${s}_alone/$RR/ens_arithmetic"
    ln -sfn "$B/fused/$RN/$s" "$B/view/${s}_blend/$RR/ens_arithmetic"
  done
}
case "$MODE" in
  variant)
    V=${3:?variant}; ROOT=${4:?smoke root}; TABLES=${5:?tables}; EV=${6:?evalset}; T=${7:?targets}
    AVGCTL=${8:?avg control}; SHA=${9:?recipe sha}; RIDGE=${10:?ridge}
    S=$ROOT/$V; RN=${V}_trainonly; RUN=$S/runs/$RN/seed0; RUNTV=$S/runs/${V}_trainval/seed0
    CFG=$KIT/tools/minicandi/configs/t434/holiday
    mkdir -p "$RUN" "$RUNTV" "$S/board/fused/_ridge/$RN"
    step 1 train 800 windows
    EXTRA_TRAIN_ARGS="--max-windows 800" bash "$J/minicandi/train.sh" "$KIT" "$CFG/${V}_trainonly.json" "$TABLES" 0 "$RUN" cpu
    [ -s "$RUN/ckpt.pt" ] && [ -s "$RUN/train_state.pt" ] && [ -e "$RUN/CAPPED" ]
    step 2 resume to 1600 windows
    EXTRA_TRAIN_ARGS="--max-windows 1600" bash "$J/minicandi/train.sh" "$KIT" "$CFG/${V}_trainonly.json" "$TABLES" 0 "$RUN" cpu
    [ -e "$RUN/DONE" ]
    step 3 train-plus-validation 400 windows
    EXTRA_TRAIN_ARGS="--max-windows 400" bash "$J/minicandi/train.sh" "$KIT" "$CFG/${V}_trainval.json" "$TABLES" 0 "$RUNTV" cpu
    [ -e "$RUNTV/DONE" ]
    step 4 cores chr21
    for t in 0 1; do
      SLURM_ARRAY_TASK_ID=$t CORE_CHROMS=chr21 bash "$J/t434/finalboard_job.sh" core "$KIT" "$RUN" "$T" "$S/cores" "$TABLES" "$EV"
    done
    step 5 mean
    bash "$J/t434/core_job.sh" mean "$KIT" "$S/cores" "$RN" 0 val arithmetic
    step 6 blend
    ln -sfn "$RIDGE" "$S/board/fused/_ridge/$RN/val"
    for t in 0 1; do
      SLURM_ARRAY_TASK_ID=$t STEPS=blend KIT=$KIT FUSED=$S/board/fused WEIGHT=0.25 TABLES=$TABLES \
        bash "$J/t434/fusion_job.sh" "$S/cores" "$RN" val chr21 "$T"
    done
    step 7 entries, render only
    views "$S/board" "$S/cores/$RN" "$RN" seed0 ens_arithmetic
    for t in 0 1; do
      SLURM_ARRAY_TASK_ID=$t ENTRY_CHROMS=chr21 ENTRY_SCORE=0 bash "$J/t434/finalboard_job.sh" entries "$KIT" "$S/board" seed0,ens_arithmetic "$T" "$TABLES" "$AVGCTL" "$SHA"
    done
    n=$(ls "$S"/board/entry/*/raw/*/*.npy | wc -l); [ "$n" = 8 ] || { echo "want 8 rendered tracks, got $n" >&2; exit 1; }
    step 8 board 4, one request
    ONION_SHARD=0/1694 ONION_REQUIRE_DONE=1 bash "$J/onion_eval/predict.sh" "$KIT" "$RUN" "$EV" "$S/icc/pred_store/seed0"
    n=$(ls "$S"/icc/pred_store/seed0/*.npz | wc -l); [ "$n" -ge 1 ] || { echo "no stored request" >&2; exit 1; }
    step 9 checks
    set +u; module load python/3.10.13; set -u
    source "$SLURM_TMPDIR/venv/bin/activate"; cd "$KIT"; export PYTHONPATH="$KIT/src:$KIT/tools:$KIT"
    python - "$RUN" "$RUNTV" "$TABLES" <<'PY'
import json, sys
from pathlib import Path
from minicandi.covariates import check_vocab
run, runtv, tables = sys.argv[1:4]
r = json.loads((Path(run) / "run.json").read_text())
assert r["windows_seen"] == 1600 and r["steps"] == 200, (r["windows_seen"], r["steps"])   # 100 steps, then the resume
print("n_resumes", r.get("n_resumes"))
assert r.get("covariate_vocab"), "run.json has no covariate_vocab"
for d in (run, runtv):
    print("check_vocab", d, "->", check_vocab(d, tables))
print("config keys beyond the base:", {k: v for k, v in r.get("config", {}).items() if k in (
    "loss_peak_weight", "multiscale_input", "loss_multiscale", "loss_multiscale_weight",
    "loss_multiscale_fixed_size", "encoder_avg_shortcut", "film_placement", "model_file",
    "train_on_validation")})
print("params", r.get("param_count"), "tables", r.get("tables_sha256"))
PY
    date -u > "$S/SMOKE_OK"; echo "SMOKE_OK $V" ;;
  down)
    ROOT=${3:?smoke root}; SRC=${4:?final cores of a seed}; TABLES=${5:?tables}; T=${6:?targets}
    AVGCTL=${7:?avg control}; SHA=${8:?recipe sha}; RIDGE=${9:?ridge}
    S=$ROOT/down; RN=down_trainonly
    mkdir -p "$S/cores/$RN/seed0/val" "$S/board/fused/_ridge/$RN"
    for tr in C02M22 C03M02; do
      [ -e "$SRC/val/$tr.h5.done" ] || { echo "$SRC/val/$tr.h5.done missing" >&2; exit 2; }
      ln -sfn "$SRC/val/$tr.h5" "$S/cores/$RN/seed0/val/$tr.h5"
      ln -sfn "$SRC/val/$tr.h5.done" "$S/cores/$RN/seed0/val/$tr.h5.done"
    done
    ln -sfn "$RIDGE" "$S/board/fused/_ridge/$RN/val"
    step 1 mean
    bash "$J/t434/core_job.sh" mean "$KIT" "$S/cores" "$RN" 0 val arithmetic
    step 2 blend
    for t in 0 1; do
      SLURM_ARRAY_TASK_ID=$t STEPS=blend KIT=$KIT FUSED=$S/board/fused WEIGHT=0.25 TABLES=$TABLES \
        bash "$J/t434/fusion_job.sh" "$S/cores" "$RN" val all "$T"
    done
    step 3 entries with the frozen scorer
    views "$S/board" "$S/cores/$RN" "$RN" seed0 ens_arithmetic
    for t in 0 1; do
      SLURM_ARRAY_TASK_ID=$t ENTRY_KEEP_RAW=0 bash "$J/t434/finalboard_job.sh" entries "$KIT" "$S/board" seed0,ens_arithmetic "$T" "$TABLES" "$AVGCTL" "$SHA"
    done
    n=$(ls "$S"/board/entry/*/scores/validation_C*M*.tsv | wc -l); [ "$n" = 8 ] || { echo "want 8 score files, got $n" >&2; exit 1; }
    date -u > "$S/SMOKE_OK"; echo "SMOKE_OK down (entries)"
    step 4 collects with 2 tracks, packed
    COLLECT_PACK=1 bash "$J/t434/finalboard_job.sh" collects "$KIT" "$S/board" 2
    step 5 the second chain skips finished work
    SLURM_ARRAY_TASK_ID=0 ENTRY_KEEP_RAW=0 bash "$J/t434/finalboard_job.sh" entries "$KIT" "$S/board" seed0,ens_arithmetic "$T" "$TABLES" "$AVGCTL" "$SHA"
    COLLECT_PACK=1 bash "$J/t434/finalboard_job.sh" collects "$KIT" "$S/board" 2
    [ "$(grep -c board_validation.tsv "$S/board/BOARDS.tsv")" = 4 ] && [ ! -d "$S/board/fused/$RN" ]
    find "$S" | wc -l
    date -u > "$S/COLLECT_OK"; echo "COLLECT_OK" ;;
  *) echo "mode must be variant or down" >&2; exit 2 ;;
esac
echo "=== smoke done $(date -u)"
