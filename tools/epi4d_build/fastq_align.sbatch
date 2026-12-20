#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fastq_aln
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=24:00:00
#SBATCH --requeue
#SBATCH --tmp=200G
#SBATCH --output=/scratch/mforooz/epi4d_build/fastq/logs/aln_%A_%a.out
# Epi4D steps G and A (BUILD_PLAN.md section 4): one unit of fastq_units.tsv per array task.
# The alignment of conversion_check/scripts/matefix_align.sbatch (HELDOUT_CAONLY.md, MATEFIX.md section 7):
# the reads of every run (SRA Open Data on AWS, else ENA) -> fastp 0.24.0 -> bowtie2 2.5.4 (--mm; PE -X 2000), with two
# changes: (0) the reads come from the SRA Open Data bucket (same reads; ENA is the fallback); (1) the index is ENCODE's GRCh38_no_alt_analysis_set_GCA_000001405.15 (ENCFF110MCL), the reference of
# the ENCODE route, in place of the Ensembl index on CVMFS (R7: "not the Epi4D reference"); (2) every run of the
# experiment is used, per mate for paired-end (matefix fixed this for single-end only).
# Output: the unfiltered, coordinate-sorted BAM (the ENCODE "unfiltered" BAM). The ENCODE filter, the Tn5 shift,
# the cross-correlation and the count are the ENCODE route's code (`epi4d build`, base_source our_filter), run by
# fastq_count.sbatch, so both routes share one count space. The FASTQ stays in dl/ until its count passes.
#   UNITS=<tsv> sbatch --array=0-524%K --export=ALL fastq_align.sbatch      (task i = data row i + 1)
exec 2>&1
set -euo pipefail
module load StdEnv/2023 bowtie2/2.5.4 samtools/1.20 fastp/0.24.0 sra-toolkit/3.0.9 >/dev/null 2>&1
B=/scratch/mforooz/epi4d_build/fastq; UNITS=${UNITS:-$B/code/fastq_units.tsv}
IDX=$B/ref/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta
UA="epi4d-build/0.1 (research script)"
col(){ awk -F'\t' -v i=$((SLURM_ARRAY_TASK_ID+2)) -v c="$1" 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR==i{print $h[c]}' $UNITS; }
U=$(col unit); SRX=$(col srx); LAY=$(col layout); URLS=$(col urls); MD5=$(col md5s); RUNS=$(col runs); RC=$(col read_count)
OUT=$B/bam/$U.raw.bam; ST=$B/meta/$U.align.txt; L=$B/meta/ledger.d/$U.tsv
mkdir -p $B/meta/ledger.d $B/dl/$U
led(){ printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$U" "$1" "$(date -u +%FT%TZ)" "${SLURM_ARRAY_JOB_ID:-0}_${SLURM_ARRAY_TASK_ID:-0}" "$(hostname)" "${2:-}" > $L; }
trap 'led failed "line $LINENO rc $?"' ERR
# any other exit (set -u, a signal) while the ledger says running is a failure
trap 'rc=$?; [ "$(cut -f2 $L 2>/dev/null)" = running ] && led failed "exit $rc"; rm -rf ${SLURM_TMPDIR:-/nonexistent}/$U' EXIT
echo "start $(date -u) $(hostname) $U $SRX $LAY restart=${SLURM_RESTART_COUNT:-0}"
if [ -s $OUT ] && [ -s $ST ]; then echo "exists $OUT"; led aligned "exists"; exit 0; fi
led running
T0=$(date +%s); t(){ echo "TIME $U $1 $(( $(date +%s) - T0 ))"; T0=$(date +%s); }
# ranged download: Nibi compute nodes get about 1 to 1.5 MB/s per connection (S3, ENA and ENCODE alike; 8 ranges
# gave 11.8 MB/s, job 30819528, 2026-12-20), so each file is fetched as NR byte ranges in parallel, each resumable
NR=${NR_RANGES:-16}
rget(){ local url=$1 out=$2 size k a b pids=""
  size=$(curl -sSfI --retry 5 "$url" | awk 'tolower($1)=="content-length:"{print $2+0}' | tail -1)
  [ -n "$size" ] && [ "$size" -gt 0 ] || return 1
  for k in $(seq 0 $((NR-1))); do a=$(( size*k/NR )); b=$(( size*(k+1)/NR - 1 ))
    ( trap - EXIT ERR   # a range subshell must not run the unit's exit trap (it marked live units failed)
      for try in 1 2 3 4 5 6; do have=$(stat -c %s $out.p$k 2>/dev/null || echo 0)
        [ $have -ge $((b-a+1)) ] && exit 0
        curl -sS --retry 5 --speed-limit 50000 --speed-time 120 -r $((a+have))-$b "$url" >> $out.p$k && continue
        sleep 20; done; [ $(stat -c %s $out.p$k) -ge $((b-a+1)) ] ) & pids="$pids $!"; done
  for k in $pids; do wait $k || return 1; done
  cat $(seq -f "$out.p%g" 0 $((NR-1))) > $out.part && [ $(stat -c %s $out.part) -eq $size ] || return 1
  mv $out.part $out; rm -f $out.p*; }
# the ENA FASTQ of run $1 into $B/dl/$U (ranged, md5 checked); used when the SRA copy is missing or unreadable
ena_fetch(){ local R=$1 i=0 u m f
  for u in ${URLS//;/ }; do i=$((i+1)); case $u in */$R/*) ;; *) continue;; esac
    m=$(echo "$MD5" | tr ';' '\n' | sed -n ${i}p); f=$B/dl/$U/$(basename $u)
    rget "$u" $f || { led failed "download $f"; exit 3; }
    echo "$m  $f" | md5sum -c - || { rm -f $f; led failed "md5 $f"; exit 3; }
  done; echo ena > $B/dl/$U/$R.ok; }
# ---- download: each run from the SRA Open Data bucket on AWS (sra-pub-run-odp; on the Nibi login node 61 MB/s
# per stream against 1.7 to 3.4 MB/s from ENA, 2026-12-20), checked by vdb-validate; a run missing there comes
# from ENA over http, md5 checked. The .sra files (or ENA FASTQ) stay in dl/<unit>/ until the count passes.
cd $B/dl/$U
for R in ${RUNS//;/ }; do
  [ -f $R.ok ] && continue
  if rget https://sra-pub-run-odp.s3.amazonaws.com/sra/$R/$R $R.sra \
     && { vdb-validate $R.sra > $R.val 2>&1; grep -q "is consistent" $R.val; }; then echo sra > $R.ok
  else
    rm -f $R.sra $R.sra.part; ena_fetch $R
  fi
done
t download; du -sb . | sed "s/^/BYTES $U /"; echo "SOURCES $U $(cat *.ok | sort | uniq -c | xargs)"
# ---- FASTQ (uncompressed, node-local), all runs in accession order, per mate for paired-end
D=$SLURM_TMPDIR/$U; mkdir -p $D/fq; cd $D
for R in ${RUNS//;/ }; do
  if [ "$(cat $B/dl/$U/$R.ok)" = sra ]; then
    # fasterq-dump 3.0.9 segfaulted on one 2024 run (SRR28859254): fall back to ENA for that run
    fasterq-dump --split-3 -e 8 -t $D/fq -O $D/fq $B/dl/$U/$R.sra >/dev/null || { echo "DUMPFAIL $U $R"; rm -f fq/${R}*;
      rm -f $B/dl/$U/$R.sra; ena_fetch $R; for f in $B/dl/$U/${R}*.fastq.gz; do zcat $f > $D/fq/$(basename $f .gz); done; }
  else
    for f in $B/dl/$U/${R}*.fastq.gz; do zcat $f > $D/fq/$(basename $f .gz); done
  fi
  if [ "$LAY" = PE ]; then cat fq/${R}_1.fastq >> in1.fq; cat fq/${R}_2.fastq >> in2.fq
  else if [ -f fq/$R.fastq ]; then cat fq/$R.fastq >> in1.fq; else cat fq/${R}_1.fastq >> in1.fq; fi; fi
  rm -f fq/${R}*.fastq
done
SPOTS=$(( $(wc -l < in1.fq) / 4 )); echo "SPOTS $U $SPOTS ena_read_count $RC"
# paired-end spots with one mate missing go to a third file (as at ENA) and are not aligned: allow 1%
[ $(( SPOTS * 100 )) -ge $(( RC * 99 )) ] && [ "$SPOTS" -le "$RC" ] || { led failed "spots $SPOTS vs ENA read_count $RC"; exit 5; }
t fastq
if [ "$LAY" = PE ]; then
  fastp -w 16 -i in1.fq -I in2.fq -o t1.fq -O t2.fq --detect_adapter_for_pe -j fp.json -h /dev/null; t trim
  rm -f in1.fq in2.fq
  bowtie2 -p 16 -X 2000 --mm -x $IDX -1 t1.fq -2 t2.fq 2> bt.log | samtools view -@ 2 -u - \
    | samtools sort -@ 8 -m 2G -T $D/srt -o raw.bam -; t align_sort
else
  AD=(); if [ -f $B/meta/$U.lowaln.txt ]; then A=$(python3 $B/code/detect_adapter.py in1.fq); echo "ADAPTER $U ${A:-none}"
    [ -n "$A" ] && AD=(--adapter_sequence $A); fi
  fastp -w 16 -i in1.fq -o t1.fq ${AD[@]+"${AD[@]}"} -j fp.json -h /dev/null; t trim
  rm -f in1.fq
  bowtie2 -p 16 --mm -x $IDX -U t1.fq 2> bt.log | samtools view -@ 2 -u - \
    | samtools sort -@ 8 -m 2G -T $D/srt -o raw.bam -; t align_sort
fi
rm -f t1.fq t2.fq
samtools quickcheck raw.bam
REC=$(samtools view -c -@ 8 raw.bam)
FPR=$(python3 -c "import json;d=json.load(open('fp.json'))['summary'];print(d['after_filtering']['total_reads'])")
# every trimmed read is one primary record (unmapped included); secondary alignments are not written by bowtie2 -k1
PRIM=$(samtools view -c -F 0x900 -@ 8 raw.bam)
[ "$PRIM" -eq "$FPR" ] || { led failed "primary $PRIM != fastp $FPR"; exit 4; }
{ echo "unit=$U"; echo "srx=$SRX"; echo "layout=$LAY"; echo "runs=$RUNS"; cat bt.log; echo "raw_records=$REC";
  echo "primary_records=$PRIM"; python3 -c "import json;d=json.load(open('fp.json'))['summary'];print('fastp_before_reads=%d fastp_after_reads=%d'%(d['before_filtering']['total_reads'],d['after_filtering']['total_reads']))";
  echo "bam_bytes=$(stat -c %s raw.bam)"; echo "bam_md5=$(md5sum raw.bam | cut -d' ' -f1)"; } > $ST.part
# an alignment rate under 80% means adapters were not removed (fastp's single-end detection can miss a custom
# adapter: SRX2236976 had 20 bp DNase tags followed by adapter, 0.00% aligned). The BAM is not kept and the unit
# gets a second pass; its reads stay in dl/.
RATE=$(grep -o '^[0-9.]*% overall alignment rate' bt.log | cut -d% -f1)
# A single-end unit gets one second pass at once, with the adapter found by detect_adapter.py; a unit that is
# still under 80% (or paired-end) is marked low_alignment and left for review.
if awk -v r="$RATE" 'BEGIN{exit !(r < 80)}'; then
  if [ "$LAY" = SE ] && [ ! -f $B/meta/$U.lowaln.txt ]; then mv $ST.part $B/meta/$U.lowaln.txt; led second_pass "$RATE%"
    cd $B; rm -rf $D; exec bash $B/code/fastq_align.sbatch; fi
  mv $ST.part $B/meta/$U.lowaln2.txt; led low_alignment "$RATE%"; exit 0; fi
cp raw.bam $OUT.part; mv $OUT.part $OUT; mv $ST.part $ST
t finish; led aligned "$(grep 'overall alignment rate' bt.log)"
echo "end $(date -u)"
