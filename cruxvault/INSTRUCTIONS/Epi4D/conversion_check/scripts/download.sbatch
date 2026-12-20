#!/bin/bash
#SBATCH -A compbio-lab
#SBATCH -J epi4d_dl
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 6:00:00
#SBATCH -o /project/compbio-lab/mfa76/epi4d_conversion/logs/dl_%j.out
# Download the development pairs: ENCODE filtered GRCh38 BAM (+ index) and the ChIP-Atlas bigWig.
# Also the Umap k50 mappability and the ENCODE GRCh38 exclusion list. Skip-if-exists.
set -euo pipefail
W=/project/compbio-lab/mfa76/epi4d_conversion
E=/project/compbio-lab/mfa76/envs/epi4d_conv/bin
UA="epi4d-conversion-check/0.1 (research script)"
PAIRS=${PAIRS:-$W/work/dev_pairs.tsv}
mkdir -p $W/data/bam $W/data/bw $W/data/ref
echo "start $(date) $(hostname) pairs=$PAIRS"
get() { [ -s "$2" ] || { curl -sSfL --retry 5 -A "$UA" -o "$2.part" "$1" && mv "$2.part" "$2"; }; }
get https://bismap.hoffmanlab.org/raw/hg38/k50.umap.bed.gz $W/data/ref/k50.umap.bed.gz
get https://www.encodeproject.org/files/ENCFF356LFX/@@download/ENCFF356LFX.bed.gz $W/data/ref/exclusion_ENCFF356LFX.bed.gz
tail -n +2 "$PAIRS" | while IFS=$'\t' read -r line; do
  srx=$(echo "$line" | cut -f2); bam=$(awk -F'\t' -v s="$srx" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} $h["srx"]==s{print $h["enc_bam"]}' "$PAIRS")
  echo "$(date +%T) $srx $bam"
  get https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/$srx.bw $W/data/bw/$srx.bw &
  get https://www.encodeproject.org/files/$bam/@@download/$bam.bam $W/data/bam/$bam.bam
  wait
  [ -s $W/data/bam/$bam.bam.bai ] || $E/samtools index -@ 8 $W/data/bam/$bam.bam
  ls -la $W/data/bam/$bam.bam $W/data/bw/$srx.bw
done
echo "end $(date)"; du -sh $W/data
