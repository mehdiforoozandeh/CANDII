#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fastq_aln
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=24:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/mforooz/epi4d_build/fastq/logs/aln_%A_%a.out
# Epi4D steps G and A (BUILD_PLAN.md section 4): one unit of fastq_units.tsv per array task.
# The alignment of conversion_check/scripts/matefix_align.sbatch (HELDOUT_CAONLY.md, MATEFIX.md section 7):
# wget FASTQ from ENA (md5 checked, resumable) -> fastp 0.24.0 -> bowtie2 2.5.4 (--mm; PE -X 2000), with two
# changes: (1) the index is ENCODE's GRCh38_no_alt_analysis_set_GCA_000001405.15 (ENCFF110MCL), the reference of
# the ENCODE route, in place of the Ensembl index on CVMFS (R7: "not the Epi4D reference"); (2) every run of the
# experiment is used, per mate for paired-end (matefix fixed this for single-end only).
# Output: the unfiltered, coordinate-sorted BAM (the ENCODE "unfiltered" BAM). The ENCODE filter, the Tn5 shift,
# the cross-correlation and the count are the ENCODE route's code (`epi4d build`, base_source our_filter), run by
# fastq_count.sbatch, so both routes share one count space. The FASTQ stays in dl/ until its count passes.
#   UNITS=<tsv> sbatch --array=0-524%K --export=ALL fastq_align.sbatch      (task i = data row i + 1)
exec 2>&1
set -euo pipefail
module load StdEnv/2023 bowtie2/2.5.4 samtools/1.20 fastp/0.24.0 >/dev/null 2>&1
B=/scratch/mforooz/epi4d_build/fastq; UNITS=${UNITS:-$B/code/fastq_units.tsv}
IDX=$B/ref/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta
UA="epi4d-build/0.1 (research script)"
col(){ awk -F'\t' -v i=$((SLURM_ARRAY_TASK_ID+2)) -v c="$1" 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR==i{print $h[c]}' $UNITS; }
U=$(col unit); SRX=$(col srx); LAY=$(col layout); URLS=$(col urls); MD5=$(col md5s)
OUT=$B/bam/$U.raw.bam; ST=$B/meta/$U.align.txt; L=$B/meta/ledger.d/$U.tsv
mkdir -p $B/meta/ledger.d $B/dl/$U
led(){ printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$U" "$1" "$(date -u +%FT%TZ)" "${SLURM_ARRAY_JOB_ID:-0}_${SLURM_ARRAY_TASK_ID:-0}" "$(hostname)" "${2:-}" > $L; }
trap 'led failed "line $LINENO rc $?"' ERR
echo "start $(date -u) $(hostname) $U $SRX $LAY restart=${SLURM_RESTART_COUNT:-0}"
if [ -s $OUT ] && [ -s $ST ]; then echo "exists $OUT"; led aligned "exists"; exit 0; fi
led running
T0=$(date +%s); t(){ echo "TIME $U $1 $(( $(date +%s) - T0 ))"; T0=$(date +%s); }
# ---- download: one wget per file, in parallel, resumable; md5 of every file
cd $B/dl/$U
i=0; pids=""; for u in ${URLS//;/ }; do i=$((i+1)); [ -f r$i.ok ] && continue
  ( wget -q -c -t 50 --waitretry=30 --read-timeout=120 -U "$UA" -O r$i.fq.gz "$u" ) & pids="$pids $!"; done
for p in $pids; do wait $p; done
i=0; for m in ${MD5//;/ }; do i=$((i+1)); [ -f r$i.ok ] && continue
  echo "$m  r$i.fq.gz" | md5sum -c - && touch r$i.ok || { rm -f r$i.fq.gz; led failed "md5 r$i"; exit 3; }; done
N=$i; t download; du -sb . | sed "s/^/BYTES $U /"
# ---- trim and align in node-local space
D=$SLURM_TMPDIR/$U; mkdir -p $D; cd $D
if [ "$LAY" = PE ]; then
  M1=""; M2=""; for k in $(seq 1 2 $N); do M1="$M1 $B/dl/$U/r$k.fq.gz"; M2="$M2 $B/dl/$U/r$((k+1)).fq.gz"; done
  cat $M1 > in1.fq.gz; cat $M2 > in2.fq.gz
  fastp -w 16 -i in1.fq.gz -I in2.fq.gz -o t1.fq.gz -O t2.fq.gz --detect_adapter_for_pe -j fp.json -h /dev/null; t trim
  rm -f in1.fq.gz in2.fq.gz
  bowtie2 -p 16 -X 2000 --mm -x $IDX -1 t1.fq.gz -2 t2.fq.gz 2> bt.log | samtools view -@ 2 -u - \
    | samtools sort -@ 8 -m 2G -T $D/srt -o raw.bam -; t align_sort
else
  cat $(seq -f "$B/dl/$U/r%g.fq.gz" 1 $N) > in1.fq.gz
  fastp -w 16 -i in1.fq.gz -o t1.fq.gz -j fp.json -h /dev/null; t trim
  rm -f in1.fq.gz
  bowtie2 -p 16 --mm -x $IDX -U t1.fq.gz 2> bt.log | samtools view -@ 2 -u - \
    | samtools sort -@ 8 -m 2G -T $D/srt -o raw.bam -; t align_sort
fi
samtools quickcheck raw.bam
REC=$(samtools view -c -@ 8 raw.bam)
FPR=$(python3 -c "import json;d=json.load(open('fp.json'))['summary'];print(d['after_filtering']['total_reads'])")
# every trimmed read is one primary record (unmapped included); secondary alignments are not written by bowtie2 -k1
PRIM=$(samtools view -c -F 0x900 -@ 8 raw.bam)
[ "$PRIM" -eq "$FPR" ] || { led failed "primary $PRIM != fastp $FPR"; exit 4; }
{ echo "unit=$U"; echo "srx=$SRX"; echo "layout=$LAY"; echo "files=$N"; cat bt.log; echo "raw_records=$REC";
  echo "primary_records=$PRIM"; python3 -c "import json;d=json.load(open('fp.json'))['summary'];print('fastp_before_reads=%d fastp_after_reads=%d'%(d['before_filtering']['total_reads'],d['after_filtering']['total_reads']))";
  echo "bam_bytes=$(stat -c %s raw.bam)"; echo "bam_md5=$(md5sum raw.bam | cut -d' ' -f1)"; } > $ST.part
cp raw.bam $OUT.part; mv $OUT.part $OUT; mv $ST.part $ST
t finish; led aligned "$(grep 'overall alignment rate' bt.log)"
echo "end $(date -u)"
