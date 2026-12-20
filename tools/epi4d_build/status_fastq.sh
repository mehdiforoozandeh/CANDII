#!/bin/bash
# Status of the Epi4D FASTQ route (G: 225 ATAC-seq and DNase-seq) and the anchors (A: 300 ChIP-seq), on Nibi.
#   bash tools/epi4d_build/status_fastq.sh          (from the laptop; one ssh call, no scheduler loop)
# Prints the units per route and state (align ledger, then count ledger), the running jobs, and the disk use.
ssh -o BatchMode=yes nibi 'B=/scratch/mforooz/epi4d_build/fastq
awk -F"\t" "NR>1{print \$1}" $B/code/fastq_units.tsv | while read u; do
  s=missing; [ -f $B/meta/ledger.d/$u.tsv ] && s=$(cut -f2 $B/meta/ledger.d/$u.tsv)
  [ -f $B/meta/ledger.d/$u.cnt.tsv ] && s=$(cut -f2 $B/meta/ledger.d/$u.cnt.tsv)
  [ "$s" = missing ] && s=not_started; echo "${u%%_*} $s"; done | sort | uniq -c
echo "jobs: $(squeue -u mforooz -h -r -n epi4d_fastq_aln,epi4d_fastq_cnt -o %T | sort | uniq -c | xargs)"
echo "disk: dl $(du -sh $B/dl 2>/dev/null | cut -f1), bam $(du -sh $B/bam 2>/dev/null | cut -f1), count $(du -sh $B/count 2>/dev/null | cut -f1)"
grep -l failed $B/meta/ledger.d/*.tsv 2>/dev/null | xargs -r cat | cut -f1,2,4,6 | head -20'
