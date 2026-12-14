#!/bin/bash
# t434 C16 late fusion job body (plan C16). Array task i = row i of the targets file. Runs ON Fir or
# Nibi from a frozen kit; C16 submits it through cruxvault/results/t434/arms/fork8/runall.sh, C22 and
# C23 submit it genome-wide.
#
#   sbatch --array=0-<n-1>%12 ... fusion_job.sh <store> <run> <split> <chroms> [targets.tsv]
#     1. ridge  python -m tools.t434.fusion ridge: the target's ridge of neighbor cell types
#               (tools/t409/late.py predict, ontology pool) on <chroms>, training rows only
#     2. blend  python -m tools.t434.fusion blend --weight $WEIGHT: every source of <store>/<run>
#               (seed<k>, ens_<rule>) for this target -> $FUSED/<run>/<source>/<split>/<track>.h5
#     3. score  only when SCORE_GRID is set (validation pilot, C16): tools.t434.arms score of the
#               fused ensemble and seeds 0,1,2 -> $SCORE_GRID/<track>.tsv
#   sbatch ... fusion_job.sh progress <log> <min lines>   sleeps 25 min, then fails unless the log
#                                                        holds at least <min lines> "blended " lines
#
# <chroms>: chr1,chr8,chr21 or all. [targets.tsv]: header with track, measurement_id, assay_class,
# extsize (ChIP-seq d) or d_xcor_encode; default /scratch/mforooz/t434/fusion/targets_<split>.tsv.
# Environment (defaults): KIT (/project/def-maxwl/mforooz/onion_kit/T434C16), FUSED (<store>_late),
# WEIGHT (0.625), TABLES (ONION/tables/eic_v1_3), AVERAGE (/scratch/mforooz/onion/aux/
# eic_v1_3_average.h5), LOOK (required for split blind: a registered look, gate open), SCORE_GRID.
# Scorer env only (python 3.11 scipy-stack, h5py); no torch.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
if [ "${1:-}" = progress ]; then
  F=${2:?log}; MIN=${3:?min lines}
  sleep 1500
  n=$(grep -c -- "blended " "$F" 2>/dev/null || true)
  echo "PROGRESS $F: ${n:-0} blended lines (need $MIN) $(date -u)"
  [ "${n:-0}" -ge "$MIN" ]
  exit
fi
STORE=${1:?store}; RUN=${2:?run}; SPLIT=${3:?split val|blind}; CHROMS=${4:?chroms}
TARGETS=${5:-/scratch/mforooz/t434/fusion/targets_${SPLIT}.tsv}
TASK=${SLURM_ARRAY_TASK_ID:-0}
KIT=${KIT:-/project/def-maxwl/mforooz/onion_kit/T434C16}
FUSED=${FUSED:-${STORE%/}_late}
WEIGHT=${WEIGHT:-0.625}
O=/project/def-maxwl/mforooz/ONION
TABLES=${TABLES:-$O/tables/eic_v1_3}
AVERAGE=${AVERAGE:-/scratch/mforooz/onion/aux/eic_v1_3_average.h5}
RIDGE=$FUSED/_ridge/$RUN/$SPLIT
case "$SPLIT" in
  val) LOOKARG=() ;;
  blind) LOOKARG=(--look "${LOOK:?split blind needs LOOK, a registered look with its gate open}") ;;
  *) echo "split must be val or blind" >&2; exit 2 ;;
esac
echo "=== t434 C16 fusion job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
echo "store=$STORE run=$RUN split=$SPLIT chroms=$CHROMS targets=$TARGETS fused=$FUSED w=$WEIGHT kit=$KIT"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_fusion"
source "$SLURM_TMPDIR/venv_fusion/bin/activate"
pip install -q --no-index h5py
case $(hostname -f) in *fir*) export EIC_CLUSTER=fir ;; *) export EIC_CLUSTER=nibi ;; esac
cd "$KIT"
t0=$(date +%s)
python -m tools.t434.fusion ridge --targets "$TARGETS" --task-id "$TASK" \
  --tables "$TABLES/measurements.tsv" --average "$AVERAGE" --chroms "$CHROMS" --out "$RIDGE"
t1=$(date +%s)
python -m tools.t434.fusion blend --store "$STORE" --run "$RUN" --split "$SPLIT" --chroms "$CHROMS" \
  --weight "$WEIGHT" --out "$FUSED" --targets "$TARGETS" --task-id "$TASK" --ridge "$RIDGE" \
  ${LOOKARG[@]+"${LOOKARG[@]}"}
t2=$(date +%s)
echo "TIMING ridge_s=$((t1 - t0)) blend_s=$((t2 - t1))"
if [ -n "${SCORE_GRID:-}" ]; then
  [ "$SPLIT" = val ] || { echo "SCORE_GRID is for the validation split only" >&2; exit 2; }
  mkdir -p "$SCORE_GRID"
  python -m tools.t434.arms score --task-id "$TASK" --targets "$TARGETS" --store "$FUSED" \
    --run "$RUN" --ensemble arithmetic --seeds 0,1,2 --tables "$TABLES" \
    --truth-cache /scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/score_cache/validation \
    --avg-ctl /scratch/mforooz/t406/F3/avg_control.h5 --pavg-root /scratch/mforooz/t406/pefold/pavg \
    --chroms "$CHROMS" --out "$SCORE_GRID"
  echo "TIMING score_s=$(($(date +%s) - t2))"
fi
echo "=== done $(date -u)"
