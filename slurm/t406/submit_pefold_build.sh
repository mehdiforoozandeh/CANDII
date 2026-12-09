#!/bin/bash
# t406 PF1a job body: the count-space Average, the role check and the eval sets of one fold table
# (tools/t406/pe_fold.py). Submitted only by cruxvault/results/t406/pefold/runall.sh, from the
# frozen per-chunk code copy; never by hand, never deploy.sh.
#
#   sbatch --array=<folds> submit_pefold_build.sh <modes> <code dir> <kit dir>
#
# <modes>: a comma list run in order, from `average`, `rolecheck`, `evalsets`. The fold j is the
# array task id (0 = the PE fold, 1-4 = the out-of-fold tables). Writes $P/done/pf<j>.DONE when
# every mode passed. Environment: kit RCP9's venv and pin (as $KIT/slurm/minicandi/predict.sh;
# `average` and `rolecheck` import torch). PYTHONPATH puts the kit's tools first, so `minicandi`
# is the code that trains on these tables; the working directory is the code copy, so
# `tools.t406.pe_fold` is this branch's.
#   average    $P/aux/eic_v1_3_2_pf<j>_average.h5 from /scratch/mforooz/onion/aux/eic_v1_3_2_average.h5
#   rolecheck  OnionDataset(<fold tables>, "train", t401 config) reads no fold row; one batch
#   evalsets   $P/eval/pf<j>/evalset.json (onion_eval evalset build, the ctables/runall.sh args);
#              fold 0 also evalset_pefold.json (14 targets) and evalset_sparse.json (43 targets)
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
MODES=${1:?modes}; CODE=${2:?code dir}; KIT=${3:?kit dir}
J=${SLURM_ARRAY_TASK_ID:?array task id = fold}
P=/scratch/mforooz/t406/pefold
D=$P/PF1a
T=$P/tables/eic_v1_3_2_pf$J
AVG=$P/aux/eic_v1_3_2_pf${J}_average.h5
REF_AVG=/scratch/mforooz/onion/aux/eic_v1_3_2_average.h5
RUNJSON=/project/def-maxwl/mforooz/ONION/runs_t401/rcp_combo_w2x_unet_ext/seed0/run.json
STRATA=/project/6014832/mforooz/ONION/eval/strata/masks.h5
STORED_SPARSE=/scratch/mforooz/t406/sparse_v132/evalset_sparse.json
FOLD=(--holdout $D/HOLDOUT_EXPERIMENTS.txt --kfold $D/kfold_assignment.tsv --fold $J)
step() { echo "[pefold] pf$J $* $(date -u +%FT%TZ)"; }
step "start job ${SLURM_JOB_ID:-local} host=$(hostname) modes=$MODES"
test -d "$T"

set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONPATH="$KIT/src:$KIT/tools" PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
cd "$CODE"
step "env ready"

for M in ${MODES//,/ }; do
  step "begin $M"
  case "$M" in
    average)
      [ -f "$AVG" ] || python -m tools.t406.pe_fold average --reference $REF_AVG --tables $T \
        --out $AVG > $D/average_pf$J.json ;;
    rolecheck)
      python -m tools.t406.pe_fold rolecheck --tables $T --average $AVG --config $RUNJSON \
        "${FOLD[@]}" > $D/rolecheck_pf$J.json ;;
    evalsets)
      mkdir -p $P/eval/pf$J
      if [ "$J" = 0 ]; then
        python -m tools.t406.pe_fold evalsets --tables $T --strata $STRATA \
          --out $P/eval/pf0/evalset.json --members $D/fold_members.tsv \
          --pefold-out $P/eval/pf0/evalset_pefold.json
        python -m tools.t406.pe_fold sparse-pf0 --stored $STORED_SPARSE --tables $T \
          --holdout $D/HOLDOUT_EXPERIMENTS.txt --changes $D/sparse_pf0_changes_job.tsv \
          --dense-pf0 $P/eval/pf0/evalset.json --out $P/eval/pf0/evalset_sparse.json
        cmp $D/sparse_pf0_changes_job.tsv $D/sparse_pf0_changes.tsv
      else
        python -m tools.t406.pe_fold evalsets --tables $T --strata $STRATA \
          --out $P/eval/pf$J/evalset.json
      fi ;;
    *) echo "unknown mode $M" >&2; exit 2 ;;
  esac
  step "end $M"
done
mkdir -p $P/done
[ "$MODES" != average,rolecheck,evalsets ] || touch $P/done/pf$J.DONE
step "done"
