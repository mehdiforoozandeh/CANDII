#!/bin/bash
# t406 E2 job body (Max's recipe port). Runs ON Fir from the frozen code copy $R/code that runall.sh
# puts there; never submitted by hand.
#   job.sh smoke    <code>        own-covariate count pass of C02M22 on chr21 (t401 model, sparse eval
#                                 set), then max |mu - stored sparse entry mu| on chr21
#   job.sh predict  <code>        array task i: the own-covariate count pass of the i-th PE fold target
#                                 (fold-0 model), genome-wide
#   job.sh grid     <code> <set> [k]  array task i: recipe.py grid on the i-th target of targets_<set>.tsv;
#                                 with k != 1 (the broad-mark scale arm, added after the first slip) on
#                                 the i-th target of targets_<set>_broad.tsv, rows to grid/<set>_k<k>_<track>.tsv
#   job.sh progress <file> <pattern> <min lines>   sleeps 30 min; fails unless the file has the lines
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
R=/scratch/mforooz/t406/recipe
KIT=/project/def-maxwl/mforooz/onion_kit/T399
SCORER=/scratch/mforooz/t399/entry/code
echo "=== t406 E2 $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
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
}
case "$MODE" in
  smoke)
    CODE=${2:?code}
    kit_env
    python "$CODE/tools/t406/recipe.py" predict --kit "$KIT" \
      --run /project/def-maxwl/mforooz/ONION/runs_t401/rcp_combo_w2x_unet_ext/seed0 \
      --tables /project/def-maxwl/mforooz/ONION/tables/eic_v1_3 \
      --evalset /scratch/mforooz/t406/sparse/evalset_sparse.json --split val \
      --track C02M22 --chroms chr21 --out "$R/smoke_pred"
    python "$CODE/tools/t406/recipe.py" compare-counts --a "$R/smoke_pred/counts/C02M22.h5" \
      --b /scratch/mforooz/t406/sparse/val_pred/t401_seed0_sparse/counts/C02M22.h5 --chroms chr21 ;;
  predict)
    CODE=${2:?code}
    kit_env
    python "$CODE/tools/t406/recipe.py" predict --kit "$KIT" \
      --run /scratch/mforooz/t406/pefold/runs/pf0/seed0 \
      --tables /scratch/mforooz/t406/pefold/tables/eic_v1_3_2_pf0 \
      --evalset /scratch/mforooz/t406/pefold/eval/pf0/evalset_pefold.json --split val \
      --task-id "$TASK" --out "$R/pred_pefold" ;;
  grid)
    CODE=${2:?code}; SET=${3:?set}; SCALE=${4:-1}
    if [ "$SCALE" = 1 ]; then TL=$CODE/targets_$SET.tsv; PFX=$SET; else TL=$CODE/targets_${SET}_broad.tsv; PFX=${SET}_k$SCALE; fi
    read -r T A K <<< "$(awk -F'\t' -v n=$((TASK + 2)) 'NR==n{print $1, $2, $3}' "$TL")"
    [ -n "${T:-}" ] || { echo "no target row for task $TASK" >&2; exit 2; }
    case "$SET" in
      sparse) E=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair; FP=/scratch/mforooz/t406/FP/pred
              Q=/scratch/mforooz/t406/sparse/val_pred/t401_seed0_sparse; TC=$E/score_cache/validation ;;
      pefold) E=/scratch/mforooz/t406/entry/pefold_pf0_seed0; FP=/scratch/mforooz/t406/pefold/PF2/pred
              Q=$R/pred_pefold; TC=/scratch/mforooz/t406/pefold/truth/pefold ;;
      *) echo "set must be sparse or pefold" >&2; exit 2 ;;
    esac
    OUT=$R/grid/${PFX}_$T.tsv
    [ -s "$OUT" ] && { echo "skip: $OUT exists"; exit 0; }
    scorer_env
    cd "$CODE"
    python -m tools.t406.recipe grid --set "$SET" --track "$T" --assay "$A" --assay-class "$K" \
      --fair-raw "$E/raw/$T/$T.npy" --fair-pred "$FP" --fair-cov "$E/covariates.tsv" \
      --req-pred "$Q" --req-cov "$R/cov_${SET}_requested.tsv" --truth-cache "$TC" \
      --scorer "$SCORER" --tmp "$SLURM_TMPDIR/grid" --out "$OUT" --scale "$SCALE" ;;
  progress)
    F=${2:?file}; PAT=${3:?pattern}; MIN=${4:?min}
    sleep 1800
    n=$(cat $F 2>/dev/null | grep -c -- "$PAT" || true)
    echo "PROGRESS $F: ${n:-0} lines match '$PAT' (need $MIN) $(date -u)"
    [ "${n:-0}" -ge "$MIN" ] ;;
  *) echo "mode must be smoke, predict, grid or progress" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
