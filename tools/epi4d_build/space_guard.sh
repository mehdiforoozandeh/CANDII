#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_space_guard
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00
# Space guard for the DRAC holiday block (2026-12-23 to 2027-01-05, no access): every hour it measures
# our /scratch use, keeps transient files small, and holds or releases our own pending epi4d_* jobs so
# that no job dies on a quota. It submits itself again 1 h later until END or $HOME/epi4d_guard_STOP.
#   CLUSTER=fir|nibi sbatch --export=ALL -o <log dir>/guard_%j.out space_guard.sh
# Limits (decimal TB; files in thousands):
#   fir   /scratch quota 19 TiB = 20.89 TB, 1,000K files: hold at 19.5 TB or 975K files, release below 19.0 TB and 960K
#   nibi  PI soft quota 20 TB: hold at 19.3 TB, release below 18.8 TB (files: same as fir)
# Held jobs are only pending jobs named epi4d_*, cromwell_* (the redo) and t434_* (miniCANDI; PI 2026-12-22; backstop at 985K, its own held ids released below 950K);
# running jobs are never touched. Every action goes to $LOG.
set -u
CL=${CLUSTER:?fir or nibi}
END=${END:-2027-01-06}
S=/scratch/mforooz
LOG=$S/epi4d_build/space_guard.log
[ -e $HOME/epi4d_guard_STOP ] && { echo "STOP file: not resubmitting"; exit 0; }
# a 7-day loop job (loop_job.sh) took over: the short self-resubmitting chain ends here
if [ -z "${LOOP:-}" ] && squeue -u $USER -h -t RUNNING -n epi4d_space_guard -o %l | grep -q "^7-"; then echo "loop job running: chain ends"; exit 0; fi
say() { echo "$(date -u +%FT%TZ) $CL $*" | tee -a $LOG; }

# 1. measure: diskusage_report gives whole TiB and K files (the enforced numbers); on Nibi, from
# 17 TiB up, a du pass (about 15 min) gives the bytes exactly
rep=$(diskusage_report --scratch 2>/dev/null | grep '/scratch (user')
tib=$(echo "$rep" | sed -E 's/.*\) *(-> *)?([0-9.]+)([TG])iB.*/\2 \3/' | awk '{print ($2=="G") ? $1/1024 : $1}')
files=$(echo "$rep" | sed -E 's/.* ([0-9]+)K\/ *[0-9]+K.*/\1/'); files=$((files * 1000))
tb=$(python3 -c "print(round($tib*1.0995,3))")
if [ $CL = fir ]; then
  HOLD_TB=19.5; REL_TB=19.0
else
  HOLD_TB=19.3; REL_TB=18.8
  if python3 -c "import sys; sys.exit(0 if $tib >= 17 else 1)"; then
    b=$(du -s --block-size=1 $S 2>/dev/null | cut -f1); tb=$(python3 -c "print(round($b/1e12,3))")
  fi
fi
kf=$((files / 1000))
say "use $tb TB, ${kf}K files"

# 2. keep transient files small (always)
if [ $CL = nibi ]; then
  # filtered BAMs of FASTQ units already counted (the store holds the counts; controls use the
  # tagAlign views, kept; the raw BAM stays in fastq/bam). Same rule as the 2026-12-22 cleanup.
  C=$S/epi4d_build/fastq/count; Lg=$S/epi4d_build/fastq/meta/ledger.d; n=0
  for f in $(grep -l -P "^[^\t]*\tcounted" $Lg/*.cnt.tsv 2>/dev/null); do
    u=$(basename $f .cnt.tsv); m=ChIP-Atlas-FASTQ.${u#*_}.pooled
    [ -f $C/store/$m/meta.json ] || continue
    for x in $C/work/$m/rep1/base/*.bam $C/work/$m/rep1/nodedup/*.bam; do
      [ -f "$x" ] && echo "$x $(stat -c %s $x)" >> $S/epi4d_build/fastq/meta/work_bams_removed_guard.txt && rm -f "$x" && n=$((n+1))
    done
  done
  [ $n -gt 0 ] && say "removed $n filtered BAMs of counted FASTQ units"
fi
# pack slurm logs older than 1 day into one tar per folder and day (files, not bytes)
for d in $S/epi4d_build/encode/pool/logs $S/epi4d_build/encode/logs $S/epi4d_build/converter/full/logs $S/epi4d_build/fastq/logs; do
  [ -d $d ] || continue
  old=$(find $d -maxdepth 1 -type f -name '*.out' -mtime +1 2>/dev/null | head -20000)
  [ -n "$old" ] || continue
  t=$d/packed_$(date -u +%Y%m%dT%H%M).tar
  echo "$old" | xargs -d '\n' tar -cf $t --remove-files 2>/dev/null && say "packed $(echo "$old" | wc -l) logs into $t"
done

# 3. hold or release our pending jobs
over=$(python3 -c "print(int($tb >= $HOLD_TB or $kf >= 975))")
under=$(python3 -c "print(int($tb < $REL_TB and $kf < 960))")
# t434_* (miniCANDI) has its own guard (holds at 975K, releases below 950K): this one holds t434_*
# only as a backstop at 985K files and releases the ids it held below 950K
T434=$(python3 -c "print(int($kf >= 985))")
ids() { squeue -u $USER -h -t "$1" -o '%i %j' | awk -v t=$T434 '($2 ~ /^(epi4d_|cromwell_)/ || (t == 1 && $2 ~ /^t434_/)) && $2 != "epi4d_space_guard" && $2 != "epi4d_enc_driver" {print $1}'; }
if [ "$over" = 1 ]; then
  j=$(ids PENDING); [ -n "$j" ] && scontrol hold $j && say "OVER LIMIT: held $(echo $j | wc -w) pending jobs"
  [ "$T434" = 1 ] && squeue -u $USER -h -t PENDING -o '%i %j %r' | awk '$2 ~ /^t434_/ && $3 ~ /JobHeldUser/ {print $1}' >> $S/epi4d_build/guard_held_t434.txt
  touch $S/epi4d_build/GUARD_OVER
elif [ "$under" = 1 ]; then
  j=$(squeue -u $USER -h -t PENDING -o '%i %j %r' | awk '$3 ~ /JobHeldUser/ && $2 ~ /^(epi4d_|cromwell_)/ {print $1}')
  [ -n "$j" ] && scontrol release $j && say "under limit: released $(echo $j | wc -w) jobs"
  rm -f $S/epi4d_build/GUARD_OVER
fi
# t434_* ids this guard held go back below 950K files (the miniCANDI guard releases only its own)
if [ $kf -lt 950 ] && [ -s $S/epi4d_build/guard_held_t434.txt ]; then
  j=$(sort -u $S/epi4d_build/guard_held_t434.txt | tr '\n' ' '); scontrol release $j 2>/dev/null
  say "below 950K: released t434 ids held by this guard: $j"; : > $S/epi4d_build/guard_held_t434.txt
fi

# 4. next run
if [ -z "${LOOP:-}" ] && [ "$(date -u +%F)" \< "$END" ]; then
  sbatch --begin=now+1hour --export=ALL -o $S/epi4d_build/guard_%j.out $S/epi4d_build/space_guard.sh
fi
