#!/bin/bash
# t434 synthetic-libraries lead: feasibility measurements, no training. Runs ON Fir.
# Code: the kit T434C30 (read-only repo code) plus the scripts of this folder under $X/code.
#   job.sh libstats            per-library statistics, covariate identifiability, mixtures
#   job.sh shortcut            array task i = PER libraries of the 89 step-1 libraries
#   job.sh idmix               the same libraries, mixture over training identities
#   job.sh layer               measurement layer without training; fitted-against-left-out gap
#   job.sh foldlibs            the libraries table of the left-out fold
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}
TASK=${SLURM_ARRAY_TASK_ID:-0}
KIT=${KITDIR:-/project/def-maxwl/mforooz/onion_kit/T434C30}   # KITDIR: the patched copy for a run with the new key
X=/scratch/mforooz/t434/leads/synthetic-libraries
RUN=/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed0
EV=/project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json
TABLES=/project/6014832/mforooz/ONION/tables/eic_v1_3
T=${SLURM_CPUS_PER_TASK:-1}
echo "=== t434 synthetic-libraries $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
source "$SLURM_TMPDIR/venv_kit/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T \
  OPENBLAS_NUM_THREADS=$T EIC_CLUSTER=fir
export PYTHONPATH="$KIT/src:$KIT/tools:$KIT"
case "$MODE" in
  libstats)
    python $X/code/libstats.py --tables $TABLES --mask /project/6014832/mforooz/ONION/genome/mask.h5 \
      --defective $KIT/tools/onion_eval/defective_rows.tsv --out $X/libstats ${LIMIT:+--limit $LIMIT} ;;
  shortcut)
    PER=${PER:-15}
    python $X/code/shortcut.py --calib-code $X/code --run "$RUN" --evalset "$EV" \
      --libs $X/code/libs.tsv --task $((TASK * PER)) --n-tasks $PER --n-regions ${NREG:-24} \
      --out $X/shortcut --threads $T ;;
  idmix)
    PER=${PER:-15}
    python $X/code/identity_mix.py --calib-code $X/code --run "$RUN" --evalset "$EV" \
      --libs $X/code/libs.tsv --task $((TASK * PER)) --n-tasks $PER --n-regions ${NREG:-24} \
      --m ${M:-8} --out $X/idmix --threads $T ;;
  layer)            # LRUN = run folder, LOUT = output name, LLIBS, LCODE, optional LTABLES, LARGS
    PER=${PER:-8}
    python $X/code/layer_step1.py --calib-code ${LCODE:-$X/code} --run "${LRUN:?}" --evalset "$EV" \
      --libs ${LLIBS:-$X/code/libs.tsv} ${LTABLES:+--tables $LTABLES} --task $((TASK * PER)) \
      --n-tasks $PER --n-regions ${NREG:-64} --out $X/layer/${LOUT:?} --threads $T ${LARGS:-} ;;
  foldlibs)         # the fold's libraries table, written with the calibration lead's code
    python /scratch/mforooz/t434/leads/calibration/code/calib_head.py libs --run "${LRUN:?}" \
      --evalset "$EV" --out $X/anon/libs_fold0.tsv \
      --tables /scratch/mforooz/t434/leads/calibration/fold/tables_fold0 \
      --fold /scratch/mforooz/t434/leads/calibration/fold/fold0.tsv ;;
  inputkey)         # the anonymous-target model: input-side covariates changed (KITDIR = patched kit)
    PER=${PER:-15}
    python $X/code/input_key.py --calib-code $X/code --run $X/anon/run_fold0/seed0 --evalset "$EV" \
      --libs $X/anon/libs_fold0.tsv --tables /scratch/mforooz/t434/leads/calibration/fold/tables_fold0 \
      --task $((TASK * PER)) --n-tasks $PER --n-regions ${NREG:-24} --out $X/inputkey --threads $T ;;
  *) echo "mode $MODE?" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
