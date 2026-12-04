#!/bin/bash
# t401 two-step rescoring. The single-step metrics jobs (score.sh with no ONION_SCORE_PHASE) score
# the model serially on one core: 6 h was not enough, and 24 h may not be either. The recipe runs
# (runs_rcp, eic_v1_2) were scored in the two-step form: predict shards into a store, then a
# metrics job with ONION_SCORE_PHASE=metrics and the reference terms of eval/eic_v1_2/baselines.
# eic_v1_3 had no baselines, so this script:
#   1. builds eval/eic_v1_3/baselines with the recipe of the eic_v1_2 set (Fir jobs
#      4581644-4581648: 4 score.sh baseline jobs at 16 CPUs / 128000M / 4 h, and oracle_floor.py
#      at 2 CPUs / 16000M / 2 h), with kit RCP9, the kit that scores the runs;
#   2. per seed, one metrics job on the existing prediction store (the 8 predict shards per seed
#      completed in submit.sh), after the baselines and after the running single-step job of that
#      seed ends (afterany). If the single-step job wrote SCORED first, score.sh skips.
# Run on the Fir login node:  DRY_RUN=1 bash submit_twostep.sh   (prints the sbatch lines)
set -euo pipefail
ONION=/project/def-maxwl/mforooz/ONION
KIT=/project/def-maxwl/mforooz/onion_kit/RCP9
T13=$ONION/tables/eic_v1_3
EV13=$ONION/eval/eic_v1_3/evalset.json
BASE=$ONION/eval/eic_v1_3/baselines
RUNS=$ONION/runs_t401/rcp_combo_w2x_unet_ext
STORE=/scratch/mforooz/onion/pred_store/runs_t401/rcp_combo_w2x_unet_ext/same_view
BLOGS=$ONION/logs
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649
COMMON=(--account=def-maxwl --parsable --exclude=$EXCL --gres=none --export=ALL)
# the single-step metrics jobs still running at submission (seed -> job id)
LEGACY=(8232249 8232248 8232250)

for s in 0 1 2; do
  [ -f "$STORE/seed$s/p256_sv/STORE.json" ] || { echo "no complete store for seed $s" >&2; exit 2; }
done
[ -e "$BASE" ] && { echo "$BASE exists: already submitted, never resubmit" >&2; exit 2; }

sb() {  # sb <name> <sbatch args...>: submit, record, print the id
  local name=$1; shift
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "sbatch ${COMMON[*]} $*" >&2; echo "DRY_$name"; return; fi
  local id; id=$(sbatch "${COMMON[@]}" "$@")
  printf '%s\t%s\n' "$name" "$id" >> "$RUNS/jobs.tsv"
  echo "$id"
}

[ "${DRY_RUN:-0}" = 1 ] || mkdir -p "$BASE"
BIDS=()
for b in marginal_nb position_average depth_only_scaling pseudoreplicate_floor; do
  BIDS+=("$(sb base_$b --job-name=onion_score_eic_v1_3_p256_$b --time=04:00:00 \
    --cpus-per-task=16 --mem=128000M --output=$BLOGS/%x_%j.out \
    $KIT/slurm/onion_eval/score.sh $KIT $EV13 $BASE/$b/seed0 baseline $b)")
done
sb base_oracle --job-name=onion_oracle_eic_v1_3_p256 --time=02:00:00 --cpus-per-task=2 \
  --mem=16000M --output=$BLOGS/%x_%j.out --wrap "set -eu; module load python/3.10.13; \
virtualenv --no-download \$SLURM_TMPDIR/venv; source \$SLURM_TMPDIR/venv/bin/activate; \
pip install --no-index --upgrade pip; pip install --no-index -r $KIT/requirements-fir.txt; \
pip install --no-index --find-links $KIT/wheels -r $KIT/requirements-pypi.txt; cd $KIT; \
export PYTHONPATH=$KIT/src:$KIT/tools PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2; \
python $KIT/tools/onion_eval/oracle_floor.py compute --evalset $EV13 \
--out $BASE/oracle_floor/seed0 --tables $T13" > /dev/null
BDEP=$(IFS=:; echo "${BIDS[*]}")

for s in 0 1 2; do
  OUT=$RUNS/seed$s
  export ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$STORE/seed$s/p256_sv ONION_REFS_FROM=$BASE
  sb metrics2_s$s --job-name=t401_ext_s$s --time=06:00:00 --cpus-per-task=16 --mem=128000M \
    --dependency=afterok:$BDEP,afterany:${LEGACY[$s]} \
    --output=$OUT/p256_sv/metrics2_%j.out \
    $KIT/slurm/onion_eval/score.sh $KIT $EV13 $OUT/p256_sv run $OUT > /dev/null
done
