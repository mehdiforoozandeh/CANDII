#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=t434_count_compare
#SBATCH --cpus-per-task=8
#SBATCH --mem=8000M
#SBATCH --time=4:00:00
#SBATCH --output=/scratch/mforooz/t434_fetch/count_compare_%j.out
# t434, coordinator ruling (1): for each of the nine named DNase experiments, compare the fetched
# ENCODE filtered alignment's read count with OUR pooled base's read count. Our base read set is
# `samtools view -F 1024 filtered.bam | bedtools bamtobed` (one line per mapped, non-duplicate
# record), so the fetched side is counted the same way: samtools view -c -F 1028, summed over
# replicates. Ours: pr1 + pr2 lines of work/<exp>/pooled.uniform/base/READSET.json.
set -uo pipefail
module load StdEnv/2023 gcc/12.3 samtools/1.20 python/3.11.5 2>/dev/null
OUT=/scratch/mforooz/t434_fetch/COUNT_COMPARE.tsv
printf 'experiment\tfetched_reads_F1028\tours_pooled_base_lines\tdifference\trelative\tper_rep_fetched\n' > $OUT
for e in ENCSR000ENI ENCSR620QNS ENCSR070CMW ENCSR731QLJ ENCSR859CZM ENCSR620WAR ENCSR000FEK ENCSR000EQB ENCSR978QUT; do
  per=""; tot=0
  for b in /scratch/mforooz/onion/work_fetch/$e/base/rep*.filtered.bam; do
    n=$(samtools view -c -F 1028 -@ 8 "$b"); per="$per$(basename $b):$n;"; tot=$((tot+n))
  done
  ours=$(python3 -c "import json;d=json.load(open('/scratch/mforooz/onion/work/$e/pooled.uniform/base/READSET.json'));print(sum(d['lines'].values()))" 2>/dev/null || echo NA)
  python3 - "$e" "$tot" "$ours" "$per" >> $OUT <<'PY'
import sys
e, f, o, per = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
if o == "NA":
    print(f"{e}\t{f}\tNA\tNA\tNA\t{per}")
else:
    o = int(o); print(f"{e}\t{f}\t{o}\t{f-o}\t{(f-o)/o:.6f}\t{per}")
PY
done
cat $OUT
