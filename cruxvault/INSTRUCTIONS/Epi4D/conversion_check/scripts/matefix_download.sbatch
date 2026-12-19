#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_dl
#SBATCH --gres=none
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=6:00:00
#SBATCH --output=/scratch/mforooz/epi4d_matefix/logs/dl_%j.out
# MATEFIX.md copy of fresh2_download.sbatch (work folder epi4d_matefix). Fir copy of download.sbatch: ENCODE filtered GRCh38 BAM (+ index), the ChIP-Atlas bigWig and the ChIP-Atlas
# bed05 peak file of every ChIP-seq row of the pair tables in PAIRS (comma list). Skip-if-exists.
exec 2>&1
set -euo pipefail
module load StdEnv/2023 samtools >/dev/null 2>&1
W=$SCRATCH/epi4d_matefix
UA="epi4d-conversion-check/0.1 (research script)"
mkdir -p $W/data/bam $W/data/bw $W/data/peaks
get() { [ -s "$2" ] || { for k in 1 2 3 4 5; do curl -sSfL --retry 5 -C - -A "$UA" -o "$2.part" "$1" && break; sleep 20; done; mv "$2.part" "$2"; }; }
for P in ${PAIRS//,/ }; do
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $h["assay"]!="ATAC-seq" && $h["assay"]!="DNase-seq"{print $h["srx"], $h["enc_bam"]}' $P |
  while read -r srx bam; do
    echo "$(date +%T) $srx $bam"
    get https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/$srx.bw $W/data/bw/$srx.bw
    get https://chip-atlas.dbcls.jp/data/hg38/eachData/bed05/$srx.05.bed $W/data/peaks/$srx.05.bed
    get https://www.encodeproject.org/files/$bam/@@download/$bam.bam $W/data/bam/$bam.bam
    [ -s $W/data/bam/$bam.bam.bai ] || samtools index -@ 4 $W/data/bam/$bam.bam
  done
done
du -sh $W/data
