#!/bin/bash
# t406 F3 job body (conversion ladder, tools/t406/pconv.py, pconv_infer.py). Runs ON Fir from the
# code copy $R/code that runall.sh puts there; never submitted by hand.
#   job.sh avgctl              class-average training control (all cells' sums + per target cell)
#   job.sh ladder [chroms]     array task i: pconv ladder on the i-th line of $R/tracks.txt
#   job.sh infer               array task i: pconv_infer on the i-th ChIP-seq target (chr21)
#   job.sh ladder_tm           array task i: pconv ladder --set tm (truth-matched settings after F1)
#   job.sh iscore              array task i: pconv infer-score on the i-th line of $R/tracks_chip.txt
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
R=/scratch/mforooz/t406/F3
CODE=${CODE:-$R/code}       # ladder_tm runs from the second frozen copy $R/code_tm
KIT=/project/def-maxwl/mforooz/onion_kit/T399
RUN=/project/def-maxwl/mforooz/ONION/runs_t401/rcp_combo_w2x_unet_ext/seed0
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EV=/scratch/mforooz/t406/sparse/evalset_sparse.json
S1_COV=/scratch/mforooz/t406/entry/val_t401_seed0_sparse/covariates.tsv
FAIR_ENTRY=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair
FAIR_PRED=/scratch/mforooz/t406/FP/pred
FLOOR=/scratch/mforooz/t399/entry/val_floor/raw
TRUTH=/scratch/mforooz/eicx/val/score_cache
echo "=== t406 F3 $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
kit_env() {            # submit_fair_val.sh predict's environment, verbatim
  set +u; module load python/3.10.13; set -u
  virtualenv -q --no-download "$SLURM_TMPDIR/venv"
  source "$SLURM_TMPDIR/venv/bin/activate"
  pip install -q --no-index --upgrade pip
  pip install -q --no-index -r "$KIT/requirements-fir.txt"
  pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
  cd "$KIT"
  source "$KIT/slurm/_kit_pin.sh"
  export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
}
scorer_env() {         # submit_fair_val.sh scorer_env, verbatim
  set +eu
  source /etc/profile >/dev/null 2>&1
  module load StdEnv/2023 python/3.11 scipy-stack || exit 3
  set -eu
  export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
  virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv"
  source "$SLURM_TMPDIR/venv/bin/activate"
  pip install -q --no-index h5py
  case $(hostname -f) in *fir*) export EIC_CLUSTER=fir ;; *) export EIC_CLUSTER=nibi ;; esac
  cd "$CODE"
  export PYTHONPATH="$CODE"
}
case "$MODE" in
  avgctl)
    scorer_env
    CELLS=$(cut -c1-3 "$R/tracks.txt" | sort -u | paste -sd, -)
    python -m tools.t406.pconv avgctl --tables "$TABLES" --cells "$CELLS" --out "$R/avg_control.h5" ;;
  ladder)
    CH=${2:-}
    T=$(sed -n "$((TASK + 1))p" "$R/tracks.txt"); [ -n "$T" ] || exit 2
    scorer_env
    OUT=$R/ladder; [ -n "$CH" ] && OUT=$R/smoke_ladder
    python -m tools.t406.pconv ladder --track "$T" --s1-cov "$S1_COV" --fair-cov "$FAIR_ENTRY/covariates.tsv" \
      --fair-pred "$FAIR_PRED" --fair-raw "$FAIR_ENTRY/raw/$T/$T.npy" --floor-raw "$FLOOR/$T/$T.npy" \
      --truth-cache "$TRUTH" --avg "$R/avg_control.h5" --out "$OUT" ${CH:+--chroms $CH} ;;
  ladder_tm)
    T=$(sed -n "$((TASK + 1))p" "$R/tracks.txt"); [ -n "$T" ] || exit 2
    scorer_env
    python -m tools.t406.pconv ladder --set tm --track "$T" --s1-cov "$S1_COV" \
      --fair-cov "$FAIR_ENTRY/covariates.tsv" --fair-pred "$FAIR_PRED" --fair-raw "$FAIR_ENTRY/raw/$T/$T.npy" \
      --truth-cache "$TRUTH" --out "$R/ladder_tm" ;;
  infer)
    kit_env
    python "$CODE/tools/t406/pconv_infer.py" --kit "$KIT" --run "$RUN" --tables "$TABLES" \
      --stats-tables "$TABLES" --evalset "$EV" --s1-cov "$S1_COV" --task-id "$TASK" --out "$R/infer" ;;
  iscore)
    T=$(sed -n "$((TASK + 1))p" "$R/tracks_chip.txt"); [ -n "$T" ] || exit 2
    scorer_env
    python -m tools.t406.pconv infer-score --track "$T" --s1-cov "$S1_COV" \
      --fair-cov "$FAIR_ENTRY/covariates.tsv" --fair-pred "$FAIR_PRED" --fair-raw "$FAIR_ENTRY/raw/$T/$T.npy" \
      --truth-cache "$TRUTH" --infer "$R/infer" --out "$R/iscore" ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
