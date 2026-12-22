#!/bin/bash
# t434 next/single job body (one model against the 3-seed ensemble). Runs ON Fir from the scratch
# kit /scratch/mforooz/t434/next/single/kit; submitted only by slurm/t434/submit_single.sh.
# Every path is an argument.
#
#   single_job.sh core <kit> <run dir> <targets.tsv> <store> <tables> <evalset> <chroms> [lab]
#       (lab = typical|own|swap, the lab_id of the request, `tools.t434.core predict --lab`)
#       array task i = row i of targets.tsv: `tools.t434.core predict --split val` (the command of
#       slurm/t434/finalboard_job.sh core). Tried up to 3 times, 90 s apart; a finished
#       chromosome is never recomputed.
#   single_job.sh score <kit> <store> <sources.tsv> <targets.tsv> <tables> <truth cache> \
#                       <avg control h5> <out dir> <chroms> [cap|notagcap] [anchor root]
#       array task i = row i of targets.tsv: `tools.t434.single score` (scorer env, no torch).
#   single_job.sh fork <kit> <config> <tables> <branch run root> <seeds a,b,c> <soup run dir>
#       trains one branch per seed (slurm/minicandi/train.sh; the config's `init_from` names the
#       shared start), then averages the branches' weights (tools/minicandi/weight_average.py soup)
#       into <soup run dir>/ckpt.pt.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode core|score|fork}
KIT=${2:?kit}
TASK=${SLURM_ARRAY_TASK_ID:-0}
echo "=== t434 single $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
case "$MODE" in
  core)
    RUN=${3:?run dir}; TG=${4:?targets}; STORE=${5:?store}; TABLES=${6:?tables}; EV=${7:?evalset}
    CHROMS=${8:?chroms}; LAB=${9:-typical}
    [ -s "$RUN/ckpt.pt" ] || { echo "$RUN: no ckpt.pt (training not finished)" >&2; exit 2; }
    set +u; module load python/3.10.13; set -u
    virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
    source "$SLURM_TMPDIR/venv_kit/bin/activate"
    pip install -q --no-index --upgrade pip
    pip install -q --no-index -r "$KIT/requirements-fir.txt"
    pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
    cd "$KIT"
    source "$KIT/slurm/_kit_pin.sh"
    export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
    ok=0
    for try in 1 2 3; do
      if python -m tools.t434.core predict --kit "$KIT" --run "$RUN" --tables "$TABLES" \
           --evalset "$EV" --split val --targets "$TG" --task-id "$TASK" --chroms "$CHROMS" \
           --out "$STORE" $([ "$LAB" = typical ] || echo --lab "$LAB"); then ok=1; break; fi
      echo "core predict try $try failed $(date -u)"
      [ "$try" = 3 ] || sleep 90
    done
    [ "$ok" = 1 ] || { echo "core predict failed 3 times" >&2; exit 1; } ;;
  score)
    STORE=${3:?store}; SRC=${4:?sources}; TG=${5:?targets}; TABLES=${6:?tables}; TC=${7:?truth cache}
    AVGCTL=${8:?avg control}; OUT=${9:?out dir}; CHROMS=${10:?chroms}; CAP=${11:-cap}; ANCHOR=${12:-}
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
    mkdir -p "$OUT"
    python -m tools.t434.single score --store "$STORE" --sources "$SRC" --targets "$TG" \
      --task-id "$TASK" --tables "$TABLES" --truth-cache "$TC" --avg-ctl "$AVGCTL" \
      --chroms "$CHROMS" --out "$OUT" $([ "$CAP" != notagcap ] || echo --no-tag-cap) \
      ${ANCHOR:+--anchor-root "$ANCHOR"} ;;
  fork)
    CFG=${3:?config}; TABLES=${4:?tables}; ROOT=${5:?branch run root}; SEEDS=${6:?seeds a,b,c}
    SOUP=${7:?soup run dir}
    CK=()
    for s in ${SEEDS//,/ }; do
      bash "$KIT/slurm/minicandi/train.sh" "$KIT" "$CFG" "$TABLES" "$s" "$ROOT/seed$s" cpu
      [ -e "$ROOT/seed$s/DONE" ] || { echo "branch seed $s did not finish" >&2; exit 1; }
      CK+=("$ROOT/seed$s/ckpt.pt")
    done
    source "$SLURM_TMPDIR/venv/bin/activate"
    cd "$KIT"
    source "$KIT/slurm/_kit_pin.sh"
    python tools/minicandi/weight_average.py --out "$SOUP" "${CK[@]}" ;;
  *) echo "mode must be core, score or fork" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
