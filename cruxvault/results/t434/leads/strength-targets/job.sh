#!/bin/bash
# t434 strength-targets lead. Runs ON Fir. Code: the kit T434LSTRENGTHTARGETS (this branch) plus
# the scripts of this folder under $X/code and the calibration lead's calib_head.py (read-only).
#   job.sh stats           array task i: per-library strength statistics (no model)
#   job.sh merge           join the parts, write $X/strength_stats.tsv, and the fold libraries
#   job.sh guard           realism guard of the redrawn targets (no model)
#   job.sh gap <name>      array task i: forward passes of run $RUN, output $X/gap/<name>
#   job.sh sd              the draw's SD per mark group from $X/gap/baseline, then the config
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}; NAME=${2:-}
TASK=${SLURM_ARRAY_TASK_ID:-0}
KIT=/project/def-maxwl/mforooz/onion_kit/T434LSTRENGTHTARGETS
X=/scratch/mforooz/t434/leads/strength-targets
CAL=/scratch/mforooz/t434/leads/calibration
TABLES=$CAL/fold/tables_fold0
EV=/project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json
MASK=/project/6014832/mforooz/ONION/genome/mask.h5
T=${SLURM_CPUS_PER_TASK:-1}
echo "=== t434 strength-targets $MODE $NAME job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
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
  stats)
    python $KIT/tools/t434/strength_stats.py rows --tables $TABLES --mask $MASK --out $X/stats \
      --task $TASK --n-tasks ${NTASKS:?} ${LIMIT:+--limit $LIMIT} ;;
  merge)
    python $KIT/tools/t434/strength_stats.py merge --mask $MASK --out $X/stats \
      --average-h5 $CAL/fold/average_fold0.h5 --stats $X/strength_stats.tsv
    python $X/code/calib_head.py libs --run $CAL/fold/run_fold0/seed0 --evalset $EV \
      --tables $TABLES --fold $CAL/fold/fold0.tsv --out $X/libs_fold0.tsv
    python $X/code/gap.py --calib-code $X/code --run x --evalset $EV --tables $TABLES \
      --libs $X/libs_fold0.tsv --task 0 --out x --list > $X/gap_libs.txt
    awk '{n[$5]++} END{for(k in n) print k, n[k]}' $X/gap_libs.txt ;;
  guard)
    python $X/code/guard.py --kit $KIT --tables $TABLES --mask $MASK --stats $X/strength_stats.tsv \
      --average-h5 $CAL/fold/average_fold0.h5 --defective $KIT/tools/onion_eval/defective_rows.tsv \
      --out $X/guard ;;
  gap)
    python $X/code/gap.py --calib-code $X/code --run "${RUN:?}" --evalset $EV --tables $TABLES \
      --libs $X/libs_fold0.tsv --task $TASK --n-tasks ${NTASKS:?} --n-regions ${NREG:-64} \
      --out $X/gap/${NAME:?} --threads $T ${ROLES:+--roles $ROLES} ;;
  sd)
    python $X/code/draw_sd.py --gap $X/gap/baseline --base-config $CAL/fold/fold0.json \
      --stats $X/strength_stats.tsv --out $X ;;
  *) echo "mode $MODE?" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
