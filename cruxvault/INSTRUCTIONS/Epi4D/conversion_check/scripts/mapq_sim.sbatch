#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_mapqsim
#SBATCH --cpus-per-task=16
#SBATCH --mem=64000M
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/mforooz/epi4d_caonly/logs/mapqsim_%A_%a.out
# Bowtie2 mappability with mismatches (DIAGNOSIS.md): every K-mer of one chromosome (stride STRIDE) is aligned
# as an error-free read with the ChIP-Atlas v1 settings (bowtie2 end-to-end, default sensitivity) to the GRCh38
# no-alt analysis set. Output: the K-mers whose alignment has MAPQ < 30 (the reads ChIP-Atlas keeps and ENCODE
# drops): origin position, reported chromosome and position, MAPQ.
# With XS=1 the K-mers that have a second-best alignment are also written (origin, chromosome, position, MAPQ,
# AS, XS) to <chrom>.xs.tsv.gz, and the output folder is k<K>xs.
# env: K, STRIDE (default 1), XS (default 0); array task i = chromosome i of CHROMS (default chr1..chr22,chrX).
exec 2>&1
set -euo pipefail
module load StdEnv/2023 bowtie2/2.5.4 samtools >/dev/null 2>&1
W=/scratch/mforooz/epi4d_caonly
IDX=/cvmfs/ref.mugqic/genomes/species/Homo_sapiens.GRCh38/genome/bowtie2_index/Homo_sapiens.GRCh38
FA=/cvmfs/ref.mugqic/genomes/species/Homo_sapiens.GRCh38/genome/Homo_sapiens.GRCh38.fa
CHROMS=${CHROMS:-$(echo chr{1..22} chrX | tr ' ' ,)}
C=$(echo $CHROMS | cut -d, -f$((SLURM_ARRAY_TASK_ID+1)))
K=${K:?}; STRIDE=${STRIDE:-1}
XS=${XS:-0}; O=$W/mapq/k$K; [ $XS = 1 ] && O=$W/mapq/k${K}xs; mkdir -p $O
[ -s $O/$C.low.tsv.gz ] && { echo exists; exit 0; }
echo "start $(date) $(hostname) $C K=$K stride=$STRIDE"
samtools faidx $FA $C | awk 'NR>1' | tr -d '\n' | tr a-z A-Z > $SLURM_TMPDIR/seq.txt
awk -v K=$K -v S=$STRIDE 'BEGIN{RS="^$"} {n=length($0); for(p=1;p+K-1<=n;p+=S){s=substr($0,p,K); if(s !~ /N/) printf ">%d\n%s\n", p-1, s}}' $SLURM_TMPDIR/seq.txt \
 | bowtie2 -p 16 --no-hd --no-unal -f -x $IDX -U - 2> $O/$C.bt2.log \
 | awk -F'\t' -v XS=$XS -v XF="gzip > $O/$C.xs.tsv.gz" '{n++; if($5<30){print $1"\t"$3"\t"$4-1"\t"$5; low++}
     if(XS==1){as="";xs=""; for(i=12;i<=NF;i++){if($i~/^AS:i:/)as=substr($i,6); if($i~/^XS:i:/)xs=substr($i,6)}
               if(xs!="") print $1"\t"$3"\t"$4-1"\t"$5"\t"as"\t"xs | XF}}
     END{print n, low > "/dev/stderr"}' 2>>$O/$C.bt2.log \
 | gzip > $O/$C.low.tsv.gz.part
mv $O/$C.low.tsv.gz.part $O/$C.low.tsv.gz
cat $O/$C.bt2.log
echo "end $(date)"
