#!/bin/bash
# t409 late fusion, seed replicate on the pilot chromosomes: the same neighbour test with the
# seed-1 control fine-tune in place of seed 0. Blends the seed-1 control's fair prediction with the
# ontology and the random-neighbour regressions (k = 5) at weight 0.625; scored with seed 1's cov.
#   bash $KIT/slurm/t409/submit_late_seed1.sh
# Appends to JOBS.tsv; refuses to run twice.
set -euo pipefail
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
S1=$R/pred/control_s1/sparse
EXCL=fc10713,fc10715,fc30238,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc20603,fc30522,fc20632
grep -q '^seed1_' "$R/JOBS.tsv" && { echo "seed replicate already submitted; never resubmit" >&2; exit 2; }
[ -s $S1/cov.tsv ] || { echo "seed-1 control cov.tsv missing" >&2; exit 2; }
cd "$R"
sb() { local name=$1; shift; local id
       id=$(sbatch --account=def-maxwl --parsable --gres=none --export=ALL --exclude=$EXCL "$@"); id=${id%%;*}
       printf '%s\t%s\n' "$name" "$id" >> "$R/JOBS.tsv"; echo "$id"; }
for P in ontology:$R/late/ontology/pred/full random:$R/sweep/late_random/pred/full; do
  sb seed1_score_${P%%:*}_w0.625 --job-name=t409_s1_${P%%:*} --time=02:00:00 --cpus-per-task=2 \
    --mem=32000M --output=$R/check/logs/%x_%j.out \
    $KIT/slurm/t409/sweep_score_job.sh s1_${P%%:*}_w0.625 ${P#*:} 0.625 $S1 >/dev/null
done
tail -n 2 "$R/JOBS.tsv"
