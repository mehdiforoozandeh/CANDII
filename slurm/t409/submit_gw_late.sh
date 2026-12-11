#!/bin/bash
# t409 genome-wide late fusion (PI 2026-12-10: "yes run late fusion genome-wide, hold off on
# intermediate"). Predictions only, no training; validation sparse set only (the regression is
# defined by the sparse kept inputs), all 23 chromosomes (chr1-22, chrX; the board's set).
#   1. control fine-tune (seed 0): EIC-fair predictions of the 43 targets (fair_protocol predict)
#   2. ontology-pool ridge regression (late_job.sh) on the 43 targets
#   3. one job: fair cov of the control, score the control, blend (regression rescaled to 50 M,
#      equal weight in log1p), score the blend, all with score3 score-fair on 23 chromosomes
#   bash $KIT/slurm/t409/submit_gw_late.sh
# Writes under /scratch/mforooz/t409/gw; appends to JOBS.tsv; refuses to run twice.
set -euo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
G=$R/gw
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2
EVS=/scratch/mforooz/t406/sparse_v132/evalset_sparse.json
CACHE=/scratch/mforooz/t406/entry/val_t401_seed0_sparse/score_cache/validation
INDEX=$KIT/cruxvault/results/t406/tracks.tsv
CHROMS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX"
EXCL=fc10713,fc10715,fc30238,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc20603,fc30522,fc20632
grep -q '^gw_predict_control' "$R/JOBS.tsv" && { echo "genome-wide late already submitted; never resubmit" >&2; exit 2; }
for p in "$EVS" "$CACHE/truth" "$R/runs/control/seed0/ckpt.pt" "$R/neighbors/ontology.tsv"; do
  [ -e "$p" ] || { echo "missing $p" >&2; exit 2; }
done
TRACKS=$(awk -F'\t' 'NR>1{printf "%s ", $1}' $KIT/cruxvault/results/t406/sparse/assignment.tsv)
[ "$(wc -w <<< "$TRACKS")" = 43 ] || { echo "assignment.tsv does not list 43 tracks" >&2; exit 2; }
mkdir -p "$G/pred/control/sparse" "$G/late/ontology" "$G/scores" "$R/logs"
cd "$R"
sb() { local name=$1; shift; local id
       id=$(sbatch --account=def-maxwl --parsable --gres=none --export=ALL --exclude=$EXCL "$@"); id=${id%%;*}
       printf '%s\t%s\n' "$name" "$id" >> "$R/JOBS.tsv"; echo "$id"; }

cat > "$G/score_job.sh" <<EOF
#!/bin/bash
set -euo pipefail
set +eu; source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; set -eu
export PYTHONUNBUFFERED=1 EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages \$SLURM_TMPDIR/venv
source \$SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py
cd $KIT
C=$G/pred/control/sparse
python3 tools/t406/fair_protocol.py cov --tables $TABLES --stats-tables $TABLES --evalset $EVS \\
  --split val --pred \$C --out \$C/cov.tsv
python -m tools.t409.score3 score-fair --pred \$C --cov \$C/cov.tsv --cache $CACHE \\
  --tracks $TRACKS --chroms $CHROMS --out $G/scores/control_sparse.tsv
python -m tools.t409.late blend --a \$C --b $G/late/ontology/pred/full \\
  --out $G/pred/late_ontology/sparse --rescale-b 5e7 --index $INDEX
python -m tools.t409.score3 score-fair --pred $G/pred/late_ontology/sparse --cov \$C/cov.tsv \\
  --cache $CACHE --tracks \$(ls $G/pred/late_ontology/sparse/counts | sed 's/[.]h5\$//') \\
  --chroms $CHROMS --out $G/scores/late_ontology_sparse.tsv
EOF
chmod +x "$G/score_job.sh"

P=$(sb gw_predict_control_sparse --job-name=t409_gw_control --time=12:00:00 --cpus-per-task=8 \
  --mem=48000M --array=0-42%12 --output=$R/logs/%x_%A_%a.out \
  $KIT/slurm/t406/submit_fair_val.sh predict $KIT $KIT --run $R/runs/control/seed0 --tables $TABLES \
  --stats-tables $TABLES --evalset $EVS --split val --out $G/pred/control/sparse)
L=$(sb gw_late_reg_ontology --job-name=t409_gw_late_ontology --time=04:00:00 --cpus-per-task=8 \
  --mem=128000M --array=0-42%12 --output=$R/logs/%x_%A_%a.out \
  $KIT/slurm/t409/late_job.sh ontology $G/late/ontology)
# afterany on the regression: two targets fail by construction (see DECISIONS.md 2026-12-10)
sb gw_score_late --job-name=t409_gw_score --time=04:00:00 --cpus-per-task=2 --mem=64000M \
  --dependency=afterok:$P,afterany:$L --kill-on-invalid-dep=yes --output=$R/logs/%x_%j.out \
  "$G/score_job.sh" > /dev/null
tail -n 3 "$R/JOBS.tsv"
