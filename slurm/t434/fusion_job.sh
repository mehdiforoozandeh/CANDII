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
# Environment (defaults are Fir paths): KIT (/project/def-maxwl/mforooz/onion_kit/T434C16),
# FUSED (<store>_late), WEIGHT (0.25, the module default), O (/project/def-maxwl/mforooz/ONION), TABLES ($O/tables/
# eic_v1_3), AVERAGE (/scratch/mforooz/onion/aux/eic_v1_3_average.h5), STEPS (ridge,blend: either
# or both), LOOK (required for a blind blend: a registered look, gate open), SCORE_GRID, and for the
# score step TRUTH_CACHE, AVG_CTL, PAVG (Fir t406 paths below).
# Blind entry (C23). Nibi was checked 2026-12-14 (login node, ls only): $O/tables/eic_v1_3/
# measurements.tsv is the same file (md5 8338e6d0...) and /scratch/mforooz/onion/aux/
# eic_v1_3_average.h5 exists (same size, 8598962401 bytes), but only 38 of the 2328 training
# counts_path files of the table exist on Nibi (the paths are absolute Fir /scratch paths). So the
# ridge runs on Fir: it reads training rows only, never a blind track, so it needs no look:
#   Fir:  STEPS=ridge FUSED=/scratch/mforooz/t434/cores_late sbatch --array=0-50%12 ... \
#           fusion_job.sh /scratch/mforooz/t434/cores <trainval run> blind all <targets_blind.tsv>
#         (targets_blind.tsv: python -m tools.t434.fusion targets --split blind --out ...)
#   copy: Fir $FUSED/_ridge/<run>/blind -> Nibi the same path (rsync -e 'ssh -o BatchMode=yes')
#   Nibi: STEPS=blend LOOK=<id> KIT=<the kit on Nibi> O=/project/def-maxwl/mforooz/ONION \
#           FUSED=/scratch/mforooz/t434/cores_late sbatch ... fusion_job.sh \
#           /scratch/mforooz/t434/cores <trainval run> blind all <targets_blind.tsv>
#         (/scratch/mforooz/t434/cores did not exist on Nibi on 2026-12-14; it is C23's store.)
# A Nibi probe of one target must check: (1) the blend step finds the Fir ridge file of that
# target under $FUSED/_ridge/<run>/blind/pred/full/counts and every source of the blind core;
# (2) its fused v has every chromosome of the core and no NaN; (3) if the ridge is ever run on
# Nibi, every Average member of the target assay and every training track of the target's cell
# has its counts_path on Nibi (else the ridge stops on a missing file).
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
WEIGHT=${WEIGHT:-0.25}   # the module default (tools/t434/fusion.py WEIGHT, PI 2026-12-19)
O=${O:-/project/def-maxwl/mforooz/ONION}
TABLES=${TABLES:-$O/tables/eic_v1_3}
STEPS=${STEPS:-ridge,blend}
TRUTH_CACHE=${TRUTH_CACHE:-/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/score_cache/validation}
AVG_CTL=${AVG_CTL:-/scratch/mforooz/t406/F3/avg_control.h5}
PAVG=${PAVG:-/scratch/mforooz/t406/pefold/pavg}
AVERAGE=${AVERAGE:-/scratch/mforooz/onion/aux/eic_v1_3_average.h5}
RIDGE=$FUSED/_ridge/$RUN/$SPLIT
case "$SPLIT" in
  val) LOOKARG=() ;;
  blind) LOOKARG=()
         case ",$STEPS," in *,blend,*)
           LOOKARG=(--look "${LOOK:?a blind blend needs LOOK, a registered look with its gate open}") ;; esac ;;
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
case ",$STEPS," in *,ridge,*)
python -m tools.t434.fusion ridge --targets "$TARGETS" --task-id "$TASK" \
  --tables "$TABLES/measurements.tsv" --average "$AVERAGE" --chroms "$CHROMS" --out "$RIDGE" ;; esac
t1=$(date +%s)
case ",$STEPS," in *,blend,*)
python -m tools.t434.fusion blend --store "$STORE" --run "$RUN" --split "$SPLIT" --chroms "$CHROMS" \
  --weight "$WEIGHT" --out "$FUSED" --targets "$TARGETS" --task-id "$TASK" --ridge "$RIDGE" \
  ${LOOKARG[@]+"${LOOKARG[@]}"} ;; esac
t2=$(date +%s)
echo "TIMING ridge_s=$((t1 - t0)) blend_s=$((t2 - t1))"
if [ -n "${SCORE_GRID:-}" ]; then
  [ "$SPLIT" = val ] || { echo "SCORE_GRID is for the validation split only" >&2; exit 2; }
  mkdir -p "$SCORE_GRID"
  python -m tools.t434.arms score --task-id "$TASK" --targets "$TARGETS" --store "$FUSED" \
    --run "$RUN" --ensemble arithmetic --seeds 0,1,2 --tables "$TABLES" \
    --truth-cache "$TRUTH_CACHE" --avg-ctl "$AVG_CTL" --pavg-root "$PAVG" \
    --chroms "$CHROMS" --out "$SCORE_GRID"
  echo "TIMING score_s=$(($(date +%s) - t2))"
fi
echo "=== done $(date -u)"
