#!/bin/bash
# Rerun the development analysis of the ChIP-Atlas conversion check on Solar. Every step skips what exists.
# Run on the Solar head node from anywhere:  bash /project/compbio-lab/mfa76/epi4d_conversion/code/runall.sh [TAG] [CHROMS]
#   TAG    pilot | it2 | it3 | genome (default it3); CHROMS default chr1,chr8,chr21 (genome: all autosomes + chrX)
# Inputs that must exist: work/pairs_all2.tsv.gz (pair candidates; built from the survey table and
# experimentList.tab, see METHODS.md section 5). Compute runs as SLURM jobs; the head node only submits.
set -euo pipefail
W=/project/compbio-lab/mfa76/epi4d_conversion; PY=/project/compbio-lab/mfa76/envs/epi4d_conv/bin/python
TAG=${1:-it3}
if [ "$TAG" = genome ]; then CHROMS=${2:-$(echo chr{1..22} chrX | tr ' ' ,)}; else CHROMS=${2:-chr1,chr8,chr21}; fi
cd $W/work
[ -s dev_pairs.tsv ] || $PY $W/code/select_pairs.py pairs_all2.tsv.gz .
[ -s enc_fraglen_dev.tsv ] || $PY $W/code/encode_fraglen.py pairs dev_pairs.tsv enc_fraglen_dev.tsv
[ -s enc_fraglen_by_target.tsv ] || sbatch --wait -A compbio-lab -J epi4d_fl -c 1 --mem=8G -t 1:00:00 -o $W/logs/fraglen_%j.out \
    --wrap "$PY $W/code/encode_fraglen.py assays $W/work/enc_fraglen_by_target.tsv"
sbatch --wait $W/code/download.sbatch
[ -s $W/out/predictd.tsv ] || sbatch --wait $W/code/predictd.sbatch
n=$(( $(wc -l < dev_pairs.tsv) - 2 ))
MEM=40G; [ "$TAG" = genome ] && MEM=110G
case $TAG in   # the build options of each round (METHODS.md section 4); the pilot and it2 used the code of their day
  it3) EXTRA="--caps 1,2 --variants center,random,local,localp1,localp4" ;;
  genome) EXTRA="--no-est --variants center,random,localp1" ;;
  *) EXTRA="" ;;
esac
TAG=$TAG CHROMS=$CHROMS EXTRA=$EXTRA sbatch --wait --mem=$MEM --export=ALL --array=0-$n $W/code/pair.sbatch
$PY $W/code/summarize.py $W/out $TAG $W/results
