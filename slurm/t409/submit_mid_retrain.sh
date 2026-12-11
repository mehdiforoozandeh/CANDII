#!/bin/bash
# t409 intermediate fusion, pilot retrain: ontology pool, branch started by a zero output projection
# (config mid_onto_out.json, cross_cell_mid_start = out), so it trains from step 1; the first
# pass's zero gate stayed below 0.009. Same fine-tune as the first pass (t401 seed 0, 40,000
# windows); predicts the 43 sparse validation targets on chr1, chr8, chr21 (EIC-fair) and scores
# them with score3 score-fair. Needs the PI's yes (intermediate fusion was on hold 2026-12-10).
#   bash $KIT/slurm/t409/submit_mid_retrain.sh
# Appends to JOBS.tsv; refuses to run twice.
set -euo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
ARM=mid_onto_out
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2
EVS=/scratch/mforooz/t406/sparse_v132/evalset_sparse.json
CACHE=/scratch/mforooz/t406/entry/val_t401_seed0_sparse/score_cache/validation
EXCL=fc10713,fc10715,fc30238,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc20603,fc30522,fc20632
grep -q "^train_$ARM" "$R/JOBS.tsv" && { echo "$ARM already submitted; never resubmit" >&2; exit 2; }
TRACKS=$(awk -F'\t' 'NR>1{printf "%s ", $1}' $KIT/cruxvault/results/t406/sparse/assignment.tsv)
cd "$R"
sb() { local name=$1; shift; local id
       id=$(sbatch --account=def-maxwl --parsable --gres=none --export=ALL --exclude=$EXCL "$@"); id=${id%%;*}
       printf '%s\t%s\n' "$name" "$id" >> "$R/JOBS.tsv"; echo "$id"; }
RUN=$R/runs/$ARM/seed0; OUT=$R/pred/$ARM/sparse; mkdir -p "$RUN" "$OUT" "$R/scores/$ARM"
T=$(sb train_$ARM --job-name=t409_$ARM --time=04:00:00 --cpus-per-task=12 --mem=48000M \
  --output=$RUN/train_%j.out \
  $KIT/slurm/minicandi/train.sh $KIT $KIT/tools/minicandi/configs/t409/$ARM.json $TABLES 0 $RUN cpu)
P=$(sb predict_${ARM}_sparse --job-name=t409_${ARM}_sparse --time=03:00:00 --cpus-per-task=8 \
  --mem=32000M --array=0-42%12 --dependency=afterok:$T --kill-on-invalid-dep=yes \
  --output=$R/logs/%x_%A_%a.out \
  $KIT/slurm/t406/submit_fair_val.sh predict $KIT $KIT --run $RUN --tables $TABLES \
  --stats-tables $TABLES --evalset $EVS --split val --out $OUT --chroms chr1,chr8,chr21)
cat > "$R/score_${ARM}_job.sh" <<EOS
#!/bin/bash
set -euo pipefail
set +eu; source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; set -eu
export PYTHONUNBUFFERED=1 EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages \$SLURM_TMPDIR/venv
source \$SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py
cd $KIT
python3 tools/t406/fair_protocol.py cov --tables $TABLES --stats-tables $TABLES --evalset $EVS \\
  --split val --pred $OUT --out $OUT/cov.tsv
python -m tools.t409.score3 score-fair --pred $OUT --cov $OUT/cov.tsv --cache $CACHE \\
  --tracks $TRACKS --out $R/scores/$ARM/sparse.tsv
EOS
chmod +x "$R/score_${ARM}_job.sh"
sb score_$ARM --job-name=t409_score_$ARM --time=02:00:00 --cpus-per-task=2 --mem=16000M \
  --dependency=afterok:$P --kill-on-invalid-dep=yes --output=$R/logs/%x_%j.out \
  "$R/score_${ARM}_job.sh" > /dev/null
tail -n 3 "$R/JOBS.tsv"
