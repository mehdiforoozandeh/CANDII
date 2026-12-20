#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fraglen_w
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=12000M
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_build/fraglen/logs/%x_%A_%a.out
# Step F2 (BUILD_PLAN.md), route B of METHODS.md section 3 step 7, one worker of an array. A worker takes units
# (srx, attempt) from the queue state/queue.tsv under a lock, one at a time, until no unit is due or less than
# 75 min of walltime is left. The array throttle is the number of concurrent streams (agent row az).
# Per unit: stream the first 5 M reads of read 1 of the run (attempts 1, 2: the run with most reads; attempt 3:
# the next-largest run when there is one), bowtie2 trimmed to 50 bp, fraglen_fastq.py (one cross-correlation:
# the 5 M prefix, or 2 M when 2 M <= reads < 5 M), d = fraglen_xcor.smooth_argmax. A stream that fails or gives
# fewer than 2 M reads goes back to the queue, due 1 h later, up to attempt 3 (agent row aq).
# Source (2026-12-20 21:30 UTC): the reads come first from the SRA Open Data bucket on AWS (sra-pub-run-odp), by
# fastq-dump -X of the same run (the same first reads, read 1 = _1 of --split-files); ENA streaming is the fallback
# when the run is missing there or fastq-dump fails. ENA refused Nibi connections in bursts (curl exit 7).
# OUT, Q, CLAIMS, PY and CLUSTER can be set in the environment (probe runs; the Fir pool).
set -uo pipefail
W=${W:-/scratch/mforooz/epi4d_build/fraglen}
module load StdEnv/2023 python/3.11.5 bowtie2/2.5.4 samtools sra-toolkit/3.0.9 >/dev/null 2>&1
PY=${PY:-$W/venv/bin/python}; OUT=${OUT:-$W/out}; SRC=${SRC:-s3}
export PYTHONPATH=$W/code
IDX=${IDX:-/cvmfs/ref.mugqic/genomes/species/Homo_sapiens.GRCh38/genome/bowtie2_index/Homo_sapiens.GRCh38}
UA="epi4d-build/1.0 (academic research)"
NMAX=5000000; NMIN=2000000
CL=${CLUSTER:-nibi}
Q=${Q:-$W/state/queue.tsv}; LOCK=$Q.lock; [ "$Q" = $W/state/queue.tsv ] && LOCK=$W/state/queue.lock
CLAIMS=${CLAIMS:-$W/state/claims.log}
T0=$(date +%s); WALL=$((3 * 3600)); NCPU=${SLURM_CPUS_PER_TASK:-4}
ME="${SLURM_ARRAY_JOB_ID:-x}_${SLURM_ARRAY_TASK_ID:-0}"
echo "worker $ME on $(hostname) start $(date -u +%FT%TZ)"

claim() {  # prints "srx<TAB>attempt" of the first due unit and removes it from the queue; empty if none is due
  ( flock -w 600 9 || exit 1
    now=$(date +%s)
    n=$(awk -F'\t' -v t=$now '$3 <= t {print NR; exit}' $Q)
    [ -z "$n" ] && exit 0
    sed -n "${n}p" $Q | cut -f1,2
    sed -i "${n}d" $Q
  ) 9>$LOCK
}
requeue() {  # srx next_attempt
  ( flock -w 600 9 && printf '%s\t%s\t%s\n' "$1" "$2" $(( $(date +%s) + 3600 )) >> $Q ) 9>$LOCK
}
record() {  # write the attempt record atomically: srx attempt run reads status reason d prefix ts ta tx bytes
  local f=$OUT/$1.a$2.json
  printf '{"srx":"%s","attempt":%s,"run":"%s","reads":%s,"status":"%s","reason":"%s","d":%s,"prefix":%s,"t_stream":%s,"t_align":%s,"t_xcor":%s,"bytes":%s,"src":"%s","cluster":"%s","worker":"%s","host":"%s","finished_utc":"%s"}\n' \
    "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" "${10}" "${11}" "${12}" "$src" "$CL" "$ME" "$(hostname)" "$(date -u +%FT%TZ)" > $f.tmp && mv $f.tmp $f
}

nu=0
while :; do
  [ $nu -ge ${MAXUNITS:-1000000} ] && { echo "MAXUNITS reached; stop"; break; }; nu=$((nu + 1))
  [ -e $W/state/STOP_${SLURM_ARRAY_JOB_ID:-x} ] && { echo "stop file; stop"; break; }
  [ $(date +%s) -ge ${DEADLINE:-1797852300} ] && { echo "time box (hour 24) reached; stop"; break; }
  left=$(( WALL - ($(date +%s) - T0) ))
  [ $left -lt 4500 ] && { echo "less than 75 min left; stop"; break; }
  u=$(claim); [ -z "$u" ] && { echo "no unit due; stop $(date -u +%FT%TZ)"; break; }
  SRX=${u%%$'\t'*}; K=${u##*$'\t'}
  row=$(awk -F'\t' -v s=$SRX 'NR==1{for(j=1;j<=NF;j++)h[$j]=j; next} $1==s{print $h["layout"]"|"$h["read_length"]"|"$h["cls"]"|"$h["runs"]"|"$h["run_reads"]"|"$h["url1"]; exit}' $W/tables/units.tsv)
  IFS='|' read -r LAY L CLS RUNS RREADS URLS <<< "$row"
  IFS=';' read -ra RA <<< "$RUNS"; IFS=';' read -ra UA_ <<< "$URLS"
  j=0; [ "$K" -ge 3 ] && [ ${#RA[@]} -gt 1 ] && j=1
  RUN=${RA[$j]:-}; URL=${UA_[$j]:-}
  echo "$(date -u +%FT%TZ) $ME claim $SRX attempt $K run $RUN" >> $CLAIMS
  echo "== $SRX attempt $K run $RUN $LAY L=$L $CLS $(date -u +%T)"
  T=${SLURM_TMPDIR:-/tmp}/$SRX.a$K; mkdir -p $T
  t0=$(date +%s); src=none; n1=0
  if [ "$SRC" = s3 ] && [ -n "$RUN" ]; then
    # the first NMAX spots of the same run from the SRA Open Data bucket; a failed or timed-out dump falls back to ENA
    timeout ${S3_TIMEOUT:-1800} fastq-dump -X $NMAX --split-files --skip-technical -O $T/s3 \
      https://sra-pub-run-odp.s3.amazonaws.com/sra/$RUN/$RUN > $T/s3.log 2>&1; src_rc=$?
    if [ $src_rc -eq 0 ] && [ -s $T/s3/${RUN}_1.fastq ]; then
      mv $T/s3/${RUN}_1.fastq $T/r1.fq; src=s3
      n1=$(( $(wc -l < $T/r1.fq) / 4 )); bytes=$(stat -c %s $T/r1.fq); why="SRA dump gave $n1 reads"
    else
      echo "S3 dump failed rc=$src_rc: $(tail -1 $T/s3.log | cut -c1-150); ENA fallback"
    fi
    rm -rf $T/s3
  fi
  if [ $src = s3 ]; then
    :
  elif [ -z "$URL" ]; then
    n1=0; bytes=0; why="no ENA FASTQ URL for run $RUN"
  else
    # The stream resumes with an HTTP range request where it broke, so a dropped connection costs no reads; the
    # bytes reach gzip in order. ENA closes Nibi connections after about 15 MB (curl exit 18, 2026-12-20), so the
    # stream resumes while it makes progress: it stops after 3 resumes in a row with no byte, or after 2700 s.
    # curl exits 23 when head has its reads and closes the pipe.
    (trap '' PIPE; off=0; k=0; ts=$(date +%s)
     while :; do
       curl -s -L --connect-timeout 60 --speed-limit 20000 --speed-time 180 --max-time 2700 -A "$UA" -r ${off}- \
         -w '%{stderr}%{size_download} %{http_code}' "$URL" 2> $T/c; rc=$?
       read -r b code < <(tr -d '\n' < $T/c; echo)
       [ "${b:-0}" -le 1000 ] && [ "${code:-0}" -ge 400 ] || off=$((off + ${b:-0}))
       echo "$rc $code ${b:-0}" >> $T/curl.log
       if [ "${b:-0}" -le 1000 ] && [ "${code:-0}" -ge 400 ]; then   # refused (ENA 403 on some Nibi nodes)
         k=$((k + 1)); [ $k -ge 4 ] && break; off=0; sleep 60; continue
       fi
       { [ $rc -eq 0 ] || [ $rc -eq 23 ]; } && break
       if [ "${b:-0}" -gt 0 ]; then k=0; else k=$((k + 1)); fi
       { [ $k -ge 3 ] || [ $(( $(date +%s) - ts )) -ge 2700 ]; } && break
       sleep 2
     done) | gzip -dc 2>/dev/null | head -n $((4 * NMAX)) > $T/r1.fq
    src=ena; n1=$(( $(wc -l < $T/r1.fq) / 4 ))
    bytes=$(awk '{s += $3} END {print s + 0}' $T/curl.log); code=$(awk '{c[$1 "/" $2]++} END {for (x in c) printf "%s%s x%d", sep, x, c[x]; sep = ","}' $T/curl.log)
    why="stream stopped at $n1 reads (curl exit/http: $code)"
  fi
  t1=$(date +%s); echo "STREAM src=$src reads=$n1 bytes=$bytes seconds=$((t1 - t0))"
  if [ $n1 -lt $NMIN ]; then
    record $SRX $K "$RUN" $n1 fail "$why" null null $((t1 - t0)) 0 0 $bytes
    [ $K -lt 3 ] && requeue $SRX $((K + 1))
    rm -rf $T; continue
  fi
  TR=$(( L > 50 ? L - 50 : 0 ))
  bowtie2 -p $NCPU --reorder -3 $TR -x $IDX -U $T/r1.fq 2> $T/bt2.log | samtools view -b -o $T/r1.bam -
  brc=${PIPESTATUS[0]}
  t2=$(date +%s); tail -1 $T/bt2.log; echo "ALIGN seconds=$((t2 - t1)) rc=$brc"
  if [ $brc -ne 0 ]; then   # e.g. a colorspace or malformed FASTQ: the same reads fail again, so no retry
    record $SRX $K "$RUN" $n1 alnfail "bowtie2 failed (exit $brc): $(grep -m1 -i 'error' $T/bt2.log | tr -d '\"\\' | cut -c1-120)" null null $((t1 - t0)) $((t2 - t1)) 0 $bytes
    rm -rf $T; continue
  fi
  NS=$(( n1 >= NMAX ? NMAX : NMIN ))
  $PY $W/code/fraglen_fastq.py $T/r1.bam $(( L < 50 ? L : 50 )) $CLS $NS $OUT/$SRX.a$K.xcor.json > $T/py.log 2>&1
  t3=$(date +%s)
  d=$($PY -c "
import json, numpy as np, sys
from fraglen_xcor import smooth_argmax
j = json.load(open('$OUT/$SRX.a$K.xcor.json'))
d = smooth_argmax(np.array(j['by_n']['$NS']['cc_head']), min($L, 50), '$CLS')
print('null' if d is None else d)" 2>>$T/py.log)
  if [ -z "$d" ]; then
    tail -5 $T/py.log
    record $SRX $K "$RUN" $n1 fail "alignment or cross-correlation error" null null $((t1 - t0)) $((t2 - t1)) $((t3 - t2)) $bytes
    [ $K -lt 3 ] && requeue $SRX $((K + 1))
  elif [ "$d" = null ]; then
    record $SRX $K "$RUN" $n1 nomax "route B: no local maximum" null $NS $((t1 - t0)) $((t2 - t1)) $((t3 - t2)) $bytes
  else
    record $SRX $K "$RUN" $n1 ok "route B, prefix $NS" $d $NS $((t1 - t0)) $((t2 - t1)) $((t3 - t2)) $bytes
  fi
  echo "DONE $SRX d=$d stream=$((t1 - t0)) align=$((t2 - t1)) xcor=$((t3 - t2)) total=$((t3 - t0))"
  rm -rf $T
done
echo "end $(date -u +%FT%TZ)"
