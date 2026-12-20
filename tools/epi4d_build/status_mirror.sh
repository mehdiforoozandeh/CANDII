#!/bin/bash
# Epi4D step M status: per cluster, files listed, ledger ok/fail/skip, .bw on disk, .part in flight, jobs.
# Fir array 11982968 was cancelled at 2026-12-20T21:13Z; its unfetched ids moved to Solar tasks 100-216
# (configs/epi4d_build/mirror_reassign.tsv). Fir lists 1-148 are kept unchanged as the record.
for c in fir solar; do
  case $c in fir) B=/scratch/mforooz/epi4d_build;; solar) B=/project/compbio-lab/mfa76/epi4d_build;; esac
  echo "== $c"
  ssh -o BatchMode=yes $c "B=$B; CL=$c"'
    echo listed $(cat $B/lists/mirror_${CL}_*.txt | wc -l)
    cat $B/ledger/mirror/${CL}_*.tsv 2>/dev/null | cut -f2 | sort | uniq -c | tr "\n" " "; echo
    echo bw_on_disk $(ls $B/mirror/bw | grep -c "\.bw$") part $(ls $B/mirror/bw | grep -c "\.part$") size $(du -sh $B/mirror/bw | cut -f1)
    squeue -u $USER -h -n epi4d_mirror -o "%i %T %M" | awk "{s[\$2]++} END{for(k in s) printf \"%s %d  \", k, s[k]; print \"\"}"
    df -h $B | tail -1' 2>&1 | grep -v -i -E "module|deprecat|vulnerab|risk|nodejs|^-+$|^$"
done
