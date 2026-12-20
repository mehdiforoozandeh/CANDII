#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_matefix_aln
#SBATCH --cpus-per-task=16
#SBATCH --mem=64000M
#SBATCH --time=12:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_matefix/logs/aln_%A_%a.out
# MATEFIX.md section 7. Copy of caonly_align.sbatch (HELDOUT_CAONLY.md) for the variable-read-length check: same steps
# and filters; the pair table is $P, the output goes to $MF/data, and the FASTQ of all runs of a single-end experiment
# are concatenated before fastp (caonly_align.sbatch trimmed only the first run).
# Reference BAM of one ChIP-Atlas-only experiment from FASTQ (ENA), then the ChIP-Atlas bigWig.
# Steps: wget FASTQ (md5 checked) -> fastp 0.24.0 -> bowtie2 2.5.4 (--mm; PE -X 2000) on the GRCh38
# no-alt analysis set index -> ENCODE ChIP-seq pipeline filters:
#   SE: samtools view -F 1804 -q 30 | sort | picard MarkDuplicates | samtools view -F 1804
#   PE: samtools view -F 1804 -f 2 -q 30 | sort -n | fixmate -r | view -F 1804 -f 2 | sort | MarkDuplicates | view -F 1804 -f 2
# Output: $W/data/bam/<SRX>.ref.bam(.bai), $W/data/bw/<SRX>.bw, $W/meta/aln_<SRX>.txt. Skip-if-exists.
exec 2>&1
set -euo pipefail
module load StdEnv/2023 bowtie2/2.5.4 samtools fastp/0.24.0 picard/3.1.0 >/dev/null 2>&1
C=$SCRATCH/epi4d_caonly; W=$SCRATCH/epi4d_matefix; P=${P:?}
mkdir -p $W/data/bam $W/data/bw $W/meta $W/fastq
IDX=/cvmfs/ref.mugqic/genomes/species/Homo_sapiens.GRCh38/genome/bowtie2_index/Homo_sapiens.GRCh38
UA="Mozilla/5.0 (compatible; research-script)"
col(){ awk -F'\t' -v i=$((SLURM_ARRAY_TASK_ID+2)) -v c="$1" 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR==i{print $h[c]}' $P; }
SRX=$(col srx); LAY=$(col layout); FTP=$(col fastq_https); MD5=$(col fastq_md5)
OUT=$W/data/bam/$SRX.ref.bam; ST=$W/meta/aln_$SRX.txt
echo "start $(date) $(hostname) $SRX $LAY"
T0=$(date +%s); t(){ echo "TIME $SRX $1 $(( $(date +%s) - T0 ))"; T0=$(date +%s); }
# downloads resume after a dropped connection (job 11303751: one wget exit 4, one curl exit 18)
if [ ! -s $W/data/bw/$SRX.bw ]; then
  for k in $(seq 1 20); do curl -sSfL --retry 5 -C - -A "$UA" -o $W/data/bw/$SRX.bw.part https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/$SRX.bw && break; sleep 30; done
  mv $W/data/bw/$SRX.bw.part $W/data/bw/$SRX.bw
fi
ls -l $W/data/bw/$SRX.bw
if [ -s $OUT.bai ]; then echo "exists $OUT"; exit 0; fi
D=$SLURM_TMPDIR/$SRX; mkdir -p $D; cd $D
# ENA over http (https to ftp.sra.ebi.ac.uk did not connect from Fir on 2026-12-17); md5 checks integrity
# a FASTQ fetched beforehand into $W/fastq (resumable login-node wget, used after jobs 11303751, 11309064 and
# 11314357 lost the ENA connection) is linked instead of downloaded; the md5 check below applies to both
pids=""; i=0; for u in ${FTP//;/ }; do i=$((i+1)); f=$W/fastq/$(basename $u); [ -s $f ] && { ln -s $f r$i.fq.gz; continue; }; wget -q -c -t 50 --waitretry=30 --read-timeout=120 -U "$UA" -O r$i.fq.gz "http://$u" & pids="$pids $!"; done
for p in $pids; do wait $p; done
i=0; for m in ${MD5//;/ }; do i=$((i+1)); echo "$m  r$i.fq.gz"; done | md5sum -c -
t download; du -sb . | sed "s/^/BYTES $SRX /"
if [ "$LAY" = PE ]; then
  fastp -w 16 -i r1.fq.gz -I r2.fq.gz -o t1.fq.gz -O t2.fq.gz --detect_adapter_for_pe -j fp.json -h /dev/null; t trim
  rm -f r1.fq.gz r2.fq.gz   # removes the link only
  bowtie2 -p 16 -X 2000 --mm -x $IDX -1 t1.fq.gz -2 t2.fq.gz 2> bt.log | samtools view -@ 4 -b -o raw.bam -; t align
  samtools view -@ 8 -F 1804 -f 2 -q 30 -u raw.bam | samtools sort -@ 8 -m 2G -n -o tmp.bam -
  samtools fixmate -@ 8 -r tmp.bam fix.bam
  samtools view -@ 8 -F 1804 -f 2 -u fix.bam | samtools sort -@ 8 -m 2G -o filt.bam -
  rm -f tmp.bam fix.bam
  FLAGS="-F 1804 -f 2"
else
  NR=$(ls r[0-9]*.fq.gz | wc -l); echo "RUNS $SRX $NR"   # the md5 loop above resets i, so count the files
  if [ $NR -gt 1 ]; then cat $(seq -f "r%g.fq.gz" 1 $NR) > all.fq.gz; else ln -s r1.fq.gz all.fq.gz; fi
  fastp -w 16 -i all.fq.gz -o t1.fq.gz -j fp.json -h /dev/null; t trim
  rm -f r*.fq.gz all.fq.gz
  bowtie2 -p 16 --mm -x $IDX -U t1.fq.gz 2> bt.log | samtools view -@ 4 -b -o raw.bam -; t align
  samtools view -@ 8 -F 1804 -q 30 -u raw.bam | samtools sort -@ 8 -m 2G -o filt.bam -
  FLAGS="-F 1804"
fi
t filter_sort
java -Xmx24g -jar $EBROOTPICARD/picard.jar MarkDuplicates INPUT=filt.bam OUTPUT=dup.bam METRICS_FILE=dup.qc \
  VALIDATION_STRINGENCY=LENIENT ASSUME_SORTED=true REMOVE_DUPLICATES=false TMP_DIR=$D 2>&1 | tail -3
samtools view -@ 8 $FLAGS -b -o nodup.bam dup.bam
samtools index nodup.bam; t markdup
{ echo "srx=$SRX"; cat bt.log; echo "raw_records=$(samtools view -c raw.bam)"; echo "filt_records=$(samtools view -c filt.bam)";
  echo "final_records=$(samtools view -c nodup.bam)"; grep -A2 "^LIBRARY" dup.qc;
  python3 -c "import json;d=json.load(open('fp.json'))['summary'];print('fastp_before_reads=%d fastp_after_reads=%d'%(d['before_filtering']['total_reads'],d['after_filtering']['total_reads']))"; } | tee $ST
mv nodup.bam.bai $OUT.bai.part; mv nodup.bam $OUT; mv $OUT.bai.part $OUT.bai
t finish; echo "end $(date)"
