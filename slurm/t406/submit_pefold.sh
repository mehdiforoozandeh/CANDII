#!/bin/bash
# t406 PF2: PE fold trainings, the fold-0 fair prediction of the 14 PE fold targets, their scoring,
# and the self-check on the stored fair sparse tracks. Runs ON Fir from a frozen per-chunk code copy
# $CODE (the chunk's runall.sh puts it there; never deploy.sh). Submitter modes print one
# "<key>\t<job id>" line per job; DRY_RUN=1 prints the sbatch lines instead.
#
#   bash $CODE/slurm/t406/submit_pefold.sh smoke          20-step training smoke of fold 0
#   bash $CODE/slurm/t406/submit_pefold.sh train <j>      fold-j training (+ 30-min progress job)
#   bash $CODE/slurm/t406/submit_pefold.sh chain <train id>
#        fold-0 PE fold prediction (afterok:<train id>), its progress job, and the scoring array
#        (aftercorr on the prediction)
#   bash $CODE/slurm/t406/submit_pefold.sh selfcheck      the 43 stored fair sparse tracks
# Job bodies (sbatch runs a spool copy of this file, so they take the code dir as an argument):
#   _score <code dir> <task>      convert one predicted target to raw -log10 p, then two rows
#                                 (official and normalized truth) by tools/t406/pefold_score.py
#   _selfcheck <code dir>         pefold_score selfcheck
#   _progress <file> <pattern> <min lines>   sleeps 30 min, fails unless the file holds at least
#                                 <min lines> lines matching the pattern
#
# Training form: Fir job 7968905 (kit RCP9's slurm/minicandi/train.sh, 12 CPUs, 48000M, 16 h, no
# GPU, its exclude list + fc30238). `train <j>` is the only way to submit a fold training. It
# refuses when <run>/DONE or <run>/SUBMITTED exists, or when a `train_pf<j>` line is in any
# $ROOT/*/JOBS.txt (each chunk's runall.sh mirrors its JOBS.txt there).
# Prediction: slurm/t406/submit_fair_val.sh predict (unchanged), kit T399, 4 CPUs, 16000M, the
# fold-0 run, tables and statistics tables, eval set eval/pf0/evalset_pefold.json, split val.
set -euo pipefail
MODE=${1:?mode}
ROOT=/scratch/mforooz/t406/pefold
C=$ROOT/PF2
TRAIN_KIT=/project/def-maxwl/mforooz/onion_kit/RCP9
PRED_KIT=/project/def-maxwl/mforooz/onion_kit/T399
SCORER=/scratch/mforooz/t399/entry/code
ENTRY=/scratch/mforooz/t406/entry/pefold_pf0_seed0
PRED=$C/pred
COV=$ENTRY/covariates.tsv
EV=$ROOT/eval/pf0/evalset_pefold.json
FAIR=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair
V132=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2
N=14
# job 7968905's exclude list (it holds fc10713 and fc10715) and the plan's fc30238
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB=(--account=def-maxwl --gres=none --exclude=$EXCL)

tables() { echo "$ROOT/tables/eic_v1_3_2_pf$1"; }
run_dir() { echo "$ROOT/runs/pf$1/seed0"; }
sub() {  # sub <sbatch args...> -> job id (or DRY with DRY_RUN=1)
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "sbatch $*" >&2; echo "DRY"; return; fi
  local j; j=$(sbatch --parsable "$@"); echo "${j%%;*}"
}
code_dir() { cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd; }
scorer_env() {  # the scorer environment of submit_fair_val.sh (function scorer_env), verbatim
  set +eu
  source /etc/profile >/dev/null 2>&1
  module load StdEnv/2023 python/3.11 scipy-stack || exit 3
  set -eu
  export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
  virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv"
  source "$SLURM_TMPDIR/venv/bin/activate"
  pip install -q --no-index h5py
  case $(hostname -f) in *fir*) export EIC_CLUSTER=fir ;; *) export EIC_CLUSTER=nibi ;; esac
}
progress() {  # progress <key> <dependency> <file> <pattern> <min lines> -> prints the line
  local G
  G=$(sub "${SB[@]}" --job-name=t406_pf2_progress_$1 --dependency="$2" --time=00:40:00 \
      --cpus-per-task=1 --mem=1000M --output=$C/logs/%x_%j.out \
      "$CODE/slurm/t406/submit_pefold.sh" _progress "$3" "$4" "$5")
  printf 'progress_%s\t%s\n' "$1" "$G"
}

case "$MODE" in
  smoke|train|chain|selfcheck) CODE=$(code_dir); mkdir -p "$C/logs" ;;
esac

case "$MODE" in
  smoke)
    RUN=$C/smoke_run
    [ ! -e "$RUN/DONE" ] || { echo "$RUN/DONE exists: not resubmitting" >&2; exit 1; }
    mkdir -p "$RUN"
    export EXTRA_TRAIN_ARGS="--max-windows 160 --log-every 1"     # 20 steps x batch 8
    T=$(sub "${SB[@]}" --export=ALL --job-name=t406_pf2_smoke --time=01:00:00 --cpus-per-task=12 \
        --mem=48000M --output=$RUN/train_%j.out \
        $TRAIN_KIT/slurm/minicandi/train.sh $TRAIN_KIT \
        $CODE/tools/minicandi/configs/t406/combo_w2x_ext_pf0.json "$(tables 0)" 0 $RUN cpu)
    printf 'smoke\t%s\n' "$T" ;;
  train)
    J=${2:?fold j}
    [[ "$J" =~ ^[0-4]$ ]] || { echo "fold must be 0-4" >&2; exit 2; }
    RUN=$(run_dir "$J")
    CFG=$CODE/tools/minicandi/configs/t406/combo_w2x_ext_pf$J.json
    test -s "$CFG"
    for f in DONE SUBMITTED; do
      [ ! -e "$RUN/$f" ] || { echo "$RUN/$f exists: not resubmitting" >&2; exit 1; }
    done
    if grep -qs -P "^train_pf$J\t" $ROOT/*/JOBS.txt; then
      echo "a train_pf$J line exists in $(grep -ls -P "^train_pf$J\t" $ROOT/*/JOBS.txt): not resubmitting" >&2
      exit 1
    fi
    mkdir -p "$RUN"
    unset EXTRA_TRAIN_ARGS                                          # the full budget
    T=$(sub "${SB[@]}" --export=ALL --job-name=t406_pf2_train_pf$J --time=16:00:00 \
        --cpus-per-task=12 --mem=48000M --output=$RUN/train_%j.out \
        $TRAIN_KIT/slurm/minicandi/train.sh $TRAIN_KIT $CFG "$(tables "$J")" 0 $RUN cpu)
    [ "${DRY_RUN:-0}" = 1 ] || echo "$T" > "$RUN/SUBMITTED"
    printf 'train_pf%s\t%s\n' "$J" "$T"
    # train.py logs step 1, then every 50 steps: 2 lines = step 50 reached
    progress "train_pf$J" "after:$T" "$RUN/log.jsonl" '"step"' 2 ;;
  chain)
    T=${2:?train job id}
    RUN=$(run_dir 0)
    TB=$(tables 0)
    mkdir -p "$ENTRY/logs" "$ENTRY/rows" "$PRED"
    python3 "$CODE/tools/t406/fair_protocol.py" cov --tables "$TB" --stats-tables "$TB" \
      --evalset "$EV" --split val --pred "$PRED" --out "$COV" >&2
    NC=$(awk 'NR>1' "$COV" | wc -l)
    [ "$NC" = "$N" ] || { echo "$COV has $NC rows, want $N" >&2; exit 1; }
    A=$(sub "${SB[@]}" --job-name=t406_pf2_pred --time=8:00:00 --cpus-per-task=4 --mem=16000M \
        --array=0-$((N - 1))%12 --dependency=afterok:$T --kill-on-invalid-dep=yes \
        --output=$C/logs/%x_%A_%a.out "$CODE/slurm/t406/submit_fair_val.sh" predict "$CODE" \
        $PRED_KIT --run "$RUN" --tables "$TB" --stats-tables "$TB" --evalset "$EV" --split val \
        --out "$PRED")
    printf 'predict\t%s\n' "$A"
    # a ChIP target logs one "<chrom>: ... bins, 2 passes" line per chromosome (chr1 ~13 min)
    progress predict "after:${A}_0" "$C/logs/t406_pf2_pred_${A}_0.out" ' bins, ' 1
    B=$(sub "${SB[@]}" --job-name=t406_pf2_score --time=1:30:00 --cpus-per-task=8 --mem=32000M \
        --array=0-$((N - 1))%12 --dependency=aftercorr:$A \
        --output=$C/logs/%x_%A_%a.out "$CODE/slurm/t406/submit_pefold.sh" _score "$CODE")
    printf 'score\t%s\n' "$B" ;;
  selfcheck)
    S=$(sub "${SB[@]}" --job-name=t406_pf2_selfcheck --time=4:00:00 --cpus-per-task=8 \
        --mem=32000M --output=$C/logs/%x_%j.out "$CODE/slurm/t406/submit_pefold.sh" _selfcheck "$CODE")
    printf 'selfcheck\t%s\n' "$S"
    progress selfcheck "after:$S" "$C/logs/t406_pf2_selfcheck_$S.out" '^\[pefold_score\] C' 1 ;;
  _score)
    CODE=${2:?code dir}; TASK=${SLURM_ARRAY_TASK_ID:-${3:-0}}
    echo "=== t406 PF2 score job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
    T=$(awk -F'\t' -v n=$((TASK + 2)) 'NR==n{print $1}' "$COV")
    [ -n "$T" ] || { echo "no covariates row for task $TASK" >&2; exit 2; }
    read -r A K <<< "$(awk -F'\t' -v t="$T" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}
      $h["track"]==t && $h["scored"]==1{print $h["assay"], $h["assay_class"]}' "$CODE/fold_members.tsv")"
    [ -n "${A:-}" ] || { echo "$T is not a scored fold member" >&2; exit 2; }
    scorer_env
    cd "$CODE"
    RAW=$ENTRY/raw/$T/$T.npy
    python -m tools.t406.pefold_score convert --scorer $SCORER --pred $PRED --cov $COV --track $T --out $RAW
    for KIND in official normalized; do
      case $KIND in official) TC=$ROOT/truth/pefold ;; normalized) TC=$ROOT/truth/pefold_norm ;; esac
      OUT=$ENTRY/rows/${T}_$KIND.tsv
      [ -s "$OUT" ] && { echo "skip: $OUT exists"; continue; }
      python -m tools.t406.pefold_score track --raw $RAW --truth-cache $TC --track $T \
        --truth-kind $KIND --average $ROOT/pavg/$A --loo 0 --set pefold --entry pefold_pf0_seed0 \
        --assay $A --assay-class $K --out $OUT
    done ;;
  _selfcheck)
    CODE=${2:?code dir}
    echo "=== t406 PF2 selfcheck job ${SLURM_JOB_ID:-local} host=$(hostname) $(date -u)"
    scorer_env
    cd "$CODE"
    python -m tools.t406.pefold_score selfcheck --entry-dir $FAIR \
      --truth-cache $FAIR/score_cache/validation --board $FAIR/board_validation.tsv \
      --scores-dir $FAIR/score_cache/validation/scores --tables $V132 --pavg-root $ROOT/pavg \
      --out $C/selfcheck_sparse.tsv --rows-out $C/sparse_rows.tsv ;;
  _progress)
    F=${2:?file}; PAT=${3:?pattern}; MIN=${4:?min}
    sleep 1800
    n=$(grep -c -- "$PAT" "$F" 2>/dev/null || true)
    echo "PROGRESS $F: ${n:-0} lines match '$PAT' (need $MIN) $(date -u)"
    [ "${n:-0}" -ge "$MIN" ] ;;
  *) echo "mode must be smoke, train, chain, selfcheck, _score, _selfcheck or _progress" >&2; exit 2 ;;
esac
