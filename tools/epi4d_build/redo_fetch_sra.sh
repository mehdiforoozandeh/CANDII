#!/bin/bash
# ENCODE-DCC redo (rulings 47, 54): login-node fetch of one unit's runs as .sra from the SRA Open Data bucket
# (the primary route of fastq_align.sbatch), checked by vdb-validate. Used after ENA refused the parallel ranged
# fetch (job 31032209, 2026-12-22). Output: in/<unit>/<run>.sra, <run>.val, fetch.ok.
#   xargs -P 6 -n 1 bash redo_fetch_sra.sh < units.txt
U=$1; R=/scratch/mforooz/epi4d_build/encode_redo; D=$R/in/$U; mkdir -p $D
[ -f $D/fetch.ok ] && exit 0
RUNS=$(awk -F'\t' -v u=$U '$1==u{print $8}' $R/meta/g_units.tsv)
T0=$(date +%s)
for r in ${RUNS//;/ }; do
  [ -f $D/$r.sraok ] && continue
  for try in 1 2 3; do
    curl -sSf --retry 5 --speed-limit 100000 --speed-time 120 -o $D/$r.sra.part https://sra-pub-run-odp.s3.amazonaws.com/sra/$r/$r \
      && mv $D/$r.sra.part $D/$r.sra && vdb-validate $D/$r.sra > $D/$r.val 2>&1 && grep -q "is consistent" $D/$r.val \
      && { touch $D/$r.sraok; break; }
    rm -f $D/$r.sra.part; sleep 15; done
  [ -f $D/$r.sraok ] || { echo "MISSING $U $r $(date -u +%T)"; exit 1; }
done
rm -f $D/fetch.failed; date -u +%FT%TZ > $D/fetch.ok; echo "OK $U sra $(du -sb $D | cut -f1) $(( $(date +%s)-T0 ))s $(date -u +%T)"
