#!/bin/bash
# t403: is ENCSR539TKY replicate 1 cut at chr4 on the ENCODE portal itself?
# Downloads its six FASTQs and ENCODE's own GRCh38 filtered BAMs of each replicate into $OUT, then
# writes $OUT/fastq_check.tsv (accession, portal md5, our md5, gzip ok, reads) and
# $OUT/bam_chroms.<acc>.txt (reads per chromosome, in file order).
#   sbatch <kit>/slurm/t403/check_539.sh /scratch/mforooz/t403/r539
#SBATCH --account=def-maxwl
#SBATCH --job-name=t403_check539
#SBATCH --output=/project/def-maxwl/mforooz/ONION/logs/t403_check539_%j.out
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8000M
#SBATCH --gres=none
set -euo pipefail
OUT="${1:?out dir}"; mkdir -p "$OUT/fastq" "$OUT/bam"
module load samtools >/dev/null 2>&1 || true
BASE=https://www.encodeproject.org/files
# accession portal_md5 (from /search type=File dataset=ENCSR539TKY, 2026-12-03)
FASTQS="ENCFF290BQP:e13e7844edb436df928fcdab6fa3fdc7 ENCFF848HSK:d18f0a31c2c5f82aa0c89a2e41ca5ad3
ENCFF295XWS:b111a2ce2789e7844cf1062394bde3af ENCFF545RKN:b0d912ea432d391466659a4c89c47093
ENCFF756KJS:1c96d0ffa38d8595c15f3beb884a4b09 ENCFF450WPF:6bc47b48f419407f3d1c895d2994a8d5"
# rep1: ENCFF867DKI (2021, from ENCFF290BQP); rep2: ENCFF790PIQ (2021)
BAMS="ENCFF867DKI ENCFF790PIQ"
printf "accession\tportal_md5\tmd5\tgzip_ok\treads\n" > "$OUT/fastq_check.tsv"
for pair in $FASTQS; do
  acc=${pair%%:*}; want=${pair#*:}; f="$OUT/fastq/$acc.fastq.gz"
  [ -s "$f" ] || curl -sSfL --retry 5 -o "$f" "$BASE/$acc/@@download/$acc.fastq.gz"
  got=$(md5sum "$f" | cut -d" " -f1)
  ok=1; gzip -t "$f" 2>/dev/null || ok=0
  n=$(( $(zcat "$f" 2>/dev/null | wc -l) / 4 ))
  printf "%s\t%s\t%s\t%s\t%s\n" "$acc" "$want" "$got" "$ok" "$n" >> "$OUT/fastq_check.tsv"
done
for acc in $BAMS; do
  b="$OUT/bam/$acc.bam"
  [ -s "$b" ] || curl -sSfL --retry 5 -o "$b" "$BASE/$acc/@@download/$acc.bam"
  samtools view -@ 4 "$b" | cut -f3 | uniq -c > "$OUT/bam_chroms.$acc.txt"
done
cat "$OUT/fastq_check.tsv"; head -30 "$OUT"/bam_chroms.*.txt
