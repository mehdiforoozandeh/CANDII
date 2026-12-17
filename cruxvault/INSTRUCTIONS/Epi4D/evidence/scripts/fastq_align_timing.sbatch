#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_aln_time
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000M
#SBATCH --time=10:00:00
#SBATCH --array=1-3
#SBATCH --output=%x_%A_%a.out
set -euo pipefail
module load StdEnv/2023 bowtie2/2.5.4 samtools fastp/0.24.0 2>/dev/null
W=$SCRATCH/epi4d_align_timing; L=$W/timing_list.tsv
IDX=/cvmfs/ref.mugqic/genomes/species/Homo_sapiens.GRCh38/genome/bowtie2_index/Homo_sapiens.GRCh38
read EXP RUN LAY FTP < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $L)
D=$SLURM_TMPDIR/$EXP; mkdir -p $D; cd $D
t(){ echo "TIME $EXP $1 $(( $(date +%s) - T0 ))"; T0=$(date +%s); }
T0=$(date +%s)
i=0; for u in ${FTP//;/ }; do i=$((i+1)); wget -q -O r$i.fq.gz "https://$u"; done
t download; du -sb . | sed "s/^/BYTES $EXP /"
if [ "$LAY" = PAIRED ]; then
  fastp -w 8 -i r1.fq.gz -I r2.fq.gz -o t1.fq.gz -O t2.fq.gz --detect_adapter_for_pe -j fp.json -h /dev/null 2>/dev/null; t trim
  bowtie2 -p 8 -X 2000 --mm -x $IDX -1 t1.fq.gz -2 t2.fq.gz 2> bt.log | samtools sort -@ 4 -m 2G -o a.bam -; t align_sort
else
  fastp -w 8 -i r1.fq.gz -o t1.fq.gz -j fp.json -h /dev/null 2>/dev/null; t trim
  bowtie2 -p 8 --mm -x $IDX -U t1.fq.gz 2> bt.log | samtools sort -@ 4 -m 2G -o a.bam -; t align_sort
fi
samtools index a.bam; t index
cat bt.log | sed "s/^/BT $EXP /"; ls -l a.bam | sed "s/^/BAM $EXP /"
