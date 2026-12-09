#!/bin/bash
# t409 late fusion on Fir, sparse set only (the regression's inputs are the sparse kept inputs):
# for each neighbour pool, the ChromImpute-like ridge regression (late_job.sh) on the 43 targets,
# chr1, chr8, chr21; then one job blends it, rescaled to the fair protocol's 50 M reads, with the
# control fine-tune's fair prediction (equal weight in log1p) and scores the blend with
# score3 score-fair against the control's predicted-control cov.tsv.
#   bash $KIT/slurm/t409/submit_late.sh
# Needs the control's sparse predictions done. Appends to JOBS.tsv; refuses to run twice.
set -euo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
CTRL=$R/pred/control/sparse
CACHE=/scratch/mforooz/t406/entry/val_t401_seed0_sparse/score_cache/validation
INDEX=$KIT/cruxvault/results/t406/tracks.tsv
EXCL=fc10713,fc10715,fc30238,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc20603
grep -q '^late_reg_empirical' "$R/JOBS.tsv" && { echo "late arm already submitted; never resubmit" >&2; exit 2; }
[ "$(ls $CTRL/counts/*.h5 | wc -l)" = 43 ] || { echo "control sparse predictions not all present" >&2; exit 2; }
TRACKS=$(awk -F'\t' 'NR>1{printf "%s ", $1}' $KIT/cruxvault/results/t406/sparse/assignment.tsv)
cd "$R"
sb() { local name=$1; shift; local id
       id=$(sbatch --account=def-maxwl --parsable --gres=none --export=ALL --exclude=$EXCL "$@"); id=${id%%;*}
       printf '%s\t%s\n' "$name" "$id" >> "$R/JOBS.tsv"; echo "$id"; }

cat > "$R/late_score_job.sh" <<EOF
#!/bin/bash
set -euo pipefail
set +eu; source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; set -eu
export PYTHONUNBUFFERED=1 EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages \$SLURM_TMPDIR/venv
source \$SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py
POOL=\$1
cd $KIT
python -m tools.t409.late blend --a $CTRL --b $R/late/\$POOL/pred/full --out $R/pred/late_\$POOL/sparse \\
  --rescale-b 5e7 --index $INDEX
mkdir -p $R/scores/late_\$POOL
python -m tools.t409.score3 score-fair --pred $R/pred/late_\$POOL/sparse --cov $CTRL/cov.tsv \\
  --cache $CACHE --tracks $TRACKS --out $R/scores/late_\$POOL/sparse.tsv
EOF
chmod +x "$R/late_score_job.sh"
mkdir -p "$R/late" "$R/logs"
for POOL in empirical ontology; do
  L=$(sb late_reg_$POOL --job-name=t409_late_$POOL --time=02:00:00 --cpus-per-task=4 --mem=64000M \
    --array=0-42%12 --output=$R/logs/%x_%A_%a.out \
    $KIT/slurm/t409/late_job.sh $POOL $R/late/$POOL --chroms chr1 chr8 chr21)
  sb late_score_$POOL --job-name=t409_late_score_$POOL --time=02:00:00 --cpus-per-task=2 \
    --mem=32000M --dependency=afterok:$L --kill-on-invalid-dep=yes \
    --output=$R/logs/%x_%j.out "$R/late_score_job.sh" $POOL > /dev/null
done
tail -n 4 "$R/JOBS.tsv"
