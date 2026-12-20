#!/bin/bash
#SBATCH -A compbio-lab
#SBATCH -J epi4d_predictd
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 2:00:00
#SBATCH -o /project/compbio-lab/mfa76/epi4d_conversion/logs/predictd_%j.out
# Second method for the reference fragment length: MACS3 predictd on chr1, chr8, chr21 of each ChIP BAM
# (PE: read 1 only, as the ENCODE xcor step). Output: out/predictd.tsv
set -uo pipefail
W=/project/compbio-lab/mfa76/epi4d_conversion; E=/project/compbio-lab/mfa76/envs/epi4d_conv/bin
PAIRS=${PAIRS:-$W/work/dev_pairs.tsv}
echo "start $(date)"; echo -e "srx\tassay\tpredictd_d" > $W/out/predictd.tsv
tail -n +2 $PAIRS | while IFS=$'\t' read -r cls srx enc assay layout rest; do
  case $assay in ATAC-seq|DNase-seq) continue;; esac
  bam=$(awk -F'\t' -v s=$srx 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} $h["srx"]==s{print $h["enc_bam"]}' $PAIRS)
  t=$W/work/pd_$srx.bam
  if [ "$layout" = PE ]; then $E/samtools view -b -f 64 -o $t $W/data/bam/$bam.bam chr1 chr8 chr21; else $E/samtools view -b -o $t $W/data/bam/$bam.bam chr1 chr8 chr21; fi
  d=$($E/macs3 predictd -i $t -f BAM -g hs 2>&1 | grep -o "predicted fragment length is [0-9]*" | grep -o "[0-9]*$")
  echo -e "$srx\t$assay\t$d" | tee -a $W/out/predictd.tsv; rm -f $t
done; echo "end $(date)"
