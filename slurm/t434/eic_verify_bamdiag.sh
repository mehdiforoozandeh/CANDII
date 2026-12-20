#!/bin/bash
# Why does a "filtered" alignment keep more reads than its "unfiltered" partner after one filter?
# Args: <out prefix> <bam A> <bam B> [filter flags]. Writes <out>.txt: flagstat of each, @PG and
# @RG lines, chr21 read names passing the filter in A only / B only / both, 5 sample records of each
# one-sided set, and MAPQ / flag histograms of the chr21 records.
set -euo pipefail
OUT=$1; A=$2; B=$3; FL=${4:--F 1804 -f 2 -q 30}
T=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/bamdiag.XXXX")
{
for x in A B; do
  f=${!x}; echo "=== $x $f"; samtools flagstat -@ 2 "$f"
  samtools view -H "$f" | grep -E "^@(PG|RG|HD)" | cut -c1-400
  samtools view $FL "$f" | awk '$3=="chr21"' > "$T/$x.sam"
  cut -f1 "$T/$x.sam" | sort -u > "$T/$x.names"
  echo "chr21 records passing '$FL': $(wc -l < "$T/$x.sam"), distinct names $(wc -l < "$T/$x.names")"
  echo "chr21 MAPQ histogram (top 8):"; samtools view "$f" | awk '$3=="chr21"{print $5}' | sort | uniq -c | sort -rn | head -8
  echo "chr21 flag histogram (top 12):"; samtools view "$f" | awk '$3=="chr21"{print $2}' | sort | uniq -c | sort -rn | head -12
done
echo "=== chr21 names passing the filter: A only $(comm -23 "$T/A.names" "$T/B.names" | wc -l), B only $(comm -13 "$T/A.names" "$T/B.names" | wc -l), both $(comm -12 "$T/A.names" "$T/B.names" | wc -l)"
comm -23 "$T/A.names" "$T/B.names" | head -5 > "$T/a5"; comm -13 "$T/A.names" "$T/B.names" | head -5 > "$T/b5"
echo "--- 5 A-only records, as in A:"; grep -F -w -f "$T/a5" "$T/A.sam" | cut -f1-9 | head -10
echo "--- the same names in B (all records, unfiltered):"; samtools view "$B" | awk '$3=="chr21"' | grep -F -w -f "$T/a5" | cut -f1-9 | head -10
echo "--- 5 B-only records, as in B:"; grep -F -w -f "$T/b5" "$T/B.sam" | cut -f1-9 | head -10
echo "--- the same names in A (all records, unfiltered):"; samtools view "$A" | awk '$3=="chr21"' | grep -F -w -f "$T/b5" | cut -f1-9 | head -10
} > "$OUT.txt" 2>&1
rm -rf "$T"
