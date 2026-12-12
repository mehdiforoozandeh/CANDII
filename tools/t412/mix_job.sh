#!/bin/bash
#SBATCH --job-name=t412-C25-mix
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --output=/project/compbio-lab/mfa76/t412/v6_work/C25/%x-%j.out
# t412 chunk C25 (D38): inputs of the exploratory chr21 training test. CPU job. One step per call:
#   cd /project/compbio-lab/mfa76/t412/code_v6_C25
#   sbatch tools/t412/mix_job.sh eval   # chr21 eval dir (prep.py eval --chroms chr21)
#   sbatch tools/t412/mix_job.sh gen    # synthetic set + the share 0.10 and 0.30 tables
#   sbatch -c 12 --mem=64G tools/t412/mix_job.sh headline <tables> <arm> <seed>
#                                       # CPU headline scores of a run trained by fastloop_job.sh
#                                       # with --skip-headline (run.py skips train and fast scores)
# eval: $DATA/eval/fastloop_chr21 from eic_v1_3_2_c3 and the PE hold-out fold, as fastloop_job.sh
#       builds the 3-chromosome eval dir, with the sparse set's regions cut to chr21.
# gen:  set $T/synth/v6_r5_c25 = the round-5 recipe of cruxvault/results/t412_v6_r5/arm_job.sh
#       (priors_v6_r5.json (D39), allocation fits/allocation.json (D19), chr21, 2 views, 3 extra
#       assays, 7 arms, LIBVAR=fitted, seed 1) with 22 cells, the count the 0.30 share needs
#       (round(0.3 x 51 / 0.7) = 22 of 51 real training cells); then synthgen.py merge real_aug_syn
#       at --syn-frac 0.1 (first 6 cells) and 0.3 (22 cells) into $DATA/arms/v6r5c25__real_aug_syn_f<f>.
# Each step skips when its output exists.
set -euo pipefail
STEP=${1:?eval, gen or headline}
T=/project/compbio-lab/mfa76/t412
CODE=${CODE:-$T/code_v6_C25}
DATA=$T/data
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
export PYTHONPATH=$CODE/src:$CODE/tools
cd "$CODE"
echo "C25 $STEP job ${SLURM_JOB_ID:-0} host $(hostname) code $CODE ($(cat VERSION)) $(date -Is)"
case $STEP in
eval)
  EV=$DATA/eval/fastloop_chr21
  if [ ! -f "$EV/baselines/oracle_floor/seed0/oracle_floor.json" ]; then
    $PY tools/t412/fastloop/prep.py eval --tables "$DATA/tables/eic_v1_3_2_c3" \
      --evalset "$DATA/eval/eic_v1_3_1_c3/evalset_sparse.json" --out "$EV" \
      --holdout-file tools/t412/pefold_holdout.txt --chroms chr21
  fi ;;
gen)
  SETNAME=v6_r5_c25; SYN=$T/synth/$SETNAME
  if [ ! -s "$SYN/TABLES_SHA256" ]; then
    REPO=$CODE SET=v6 PRIORS=$CODE/tools/t412/priors_v6_r5.json OUT=$SYN CHROMS=chr21 \
      N_CELLS=22 N_EXTRA=3 VIEWS=2 ARMS=depth0.50,depth0.25,depth0.125,mapq0,nodedup,crop36,crop50 \
      ALLOCATION=$CODE/tools/t412/fits/allocation.json LIBVAR=fitted SEED=1 \
      bash tools/t412/synthgen_job.sh
  fi
  echo "generated $(date -Is)"
  for f in 0.1 0.3; do
    arm=v6r5c25__real_aug_syn_f$f
    [ -e "$DATA/arms/$arm/tables" ] && { echo "skip $arm"; continue; }
    mkdir -p "$DATA/arms/$arm"
    $PY tools/t412/synthgen.py merge --real-tables "$DATA/tables/eic_v1_3_2_c3" \
      --syn-tables "$SYN/tables/synth" --mix real_aug_syn --genome "$DATA/genome" \
      --exclude-experiments tools/t412/pefold_exclude.txt --syn-frac "$f" \
      --out "$DATA/arms/$arm/tables" --name eic_v1_3_2_c3_real_aug_syn
    echo "built $arm"
  done ;;
headline)
  TABLES=${2:?}; NAME=${3:?}; SEED=${4:?}
  export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-12} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-12}
  $PY tools/t412/fastloop/run.py --tables "$TABLES" --name "$NAME" --seed "$SEED" --device cpu \
    --workers "${SLURM_CPUS_PER_TASK:-12}" --chroms chr21 --eval-dir "$DATA/eval/fastloop_chr21" \
    --out-root "$T/fastloop_chr21" ;;
*) echo "unknown step $STEP"; exit 2 ;;
esac
echo "C25_MIX_DONE $STEP $(date -Is)"
