#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=e4redo_fetch
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=7:00:00
#SBATCH --output=/scratch/mforooz/epi4d_build/encode_redo/logs/fetch_%A_%a.out
# ENCODE-DCC pipeline redo of the 225 ChIP-Atlas ATAC/DNase units (PI rulings 47, 54): download only.
# Array task t fetches, one after another, the units on line t+1 of $PLAN (unit names). Each FASTQ of the unit
# comes from its ENA url in fastq_units.tsv, as NR byte ranges in parallel (the ranged fetch of fastq_align.sbatch),
# and must match the ENA md5. Output: $R/in/<unit>/<file>.fastq.gz and $R/in/<unit>/fetch.ok. No alignment.
#   PLAN=<file> sbatch --array=0-<n-1> --export=ALL redo_fetch.sbatch
set -u
R=/scratch/mforooz/epi4d_build/encode_redo; UNITS=$R/meta/g_units.tsv   # the G_ rows of fastq_units.tsv, no header
NR=${NR_RANGES:-16}
rget(){ local url=$1 out=$2 size k a b pids=""
  size=$(curl -sSfI --retry 5 "$url" | awk 'tolower($1)=="content-length:"{print $2+0}' | tail -1)
  [ -n "$size" ] && [ "$size" -gt 0 ] || return 1
  for k in $(seq 0 $((NR-1))); do a=$(( size*k/NR )); b=$(( size*(k+1)/NR - 1 ))
    ( for try in 1 2 3 4 5 6 7 8; do have=$(stat -c %s $out.p$k 2>/dev/null || echo 0)
        [ $have -ge $((b-a+1)) ] && exit 0
        curl -sS --retry 5 --speed-limit 50000 --speed-time 120 -r $((a+have))-$b "$url" >> $out.p$k && continue
        sleep 20; done; [ $(stat -c %s $out.p$k) -ge $((b-a+1)) ] ) & pids="$pids $!"; done
  for k in $pids; do wait $k || return 1; done
  cat $(seq -f "$out.p%g" 0 $((NR-1))) > $out.part && [ $(stat -c %s $out.part) -eq $size ] || return 1
  mv $out.part $out; rm -f $out.p*; }
for U in $(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" ${PLAN:?}); do
  D=$R/in/$U; mkdir -p $D
  [ -f $D/fetch.ok ] && { echo "skip $U"; continue; }
  line=$(awk -F'\t' -v u=$U '$1==u' $UNITS); URLS=$(echo "$line" | cut -f12); MD5=$(echo "$line" | cut -f13)
  i=0; bad=0; T0=$(date +%s)
  for u in ${URLS//;/ }; do i=$((i+1)); m=$(echo "$MD5" | tr ';' '\n' | sed -n ${i}p); f=$D/$(basename $u)
    if [ -s $f ] && echo "$m  $f" | md5sum -c --status -; then continue; fi
    ok=0; for attempt in 1 2 3; do
      rget "$u" $f && echo "$m  $f" | md5sum -c --status - && { ok=1; break; }
      echo "retry $U $(basename $u) attempt $attempt"; rm -f $f $f.part $f.p*; sleep 30; done
    [ $ok = 1 ] || { bad=1; echo "FAIL $U $(basename $u)"; }
  done
  if [ $bad = 0 ]; then date -u +%FT%TZ > $D/fetch.ok; echo "OK $U $(du -sb $D | cut -f1) bytes $(( $(date +%s)-T0 )) s"
  else echo "MISSING $U" > $D/fetch.failed; fi
done
echo "end $(date -u)"
