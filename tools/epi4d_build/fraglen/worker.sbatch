#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fraglen_w
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=12000M
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_build/fraglen/logs/%x_%A_%a.out
# Step F2 (BUILD_PLAN.md), route B of METHODS.md section 3 step 7, one worker of an array. Since 2026-12-20 22:00
# UTC (PI ruling: a download never waits for an alignment) a worker has one MODE:
#   MODE=dl  (job name epi4d_fraglen_w): takes units (srx, attempt) from state/queue.tsv under a lock, saves the
#            first 5 M reads of read 1 to reads/<srx>.a<k>.fq.gz and appends the unit to state/aq.tsv. It stops
#            claiming at DEADLINE (ruling 36 as moved: 2026-12-22 08:00 UTC).
#   MODE=aln (job name epi4d_fraglen_a): takes units from state/aq.tsv, bowtie2 trimmed to 50 bp, fraglen_fastq.py
#            (one cross-correlation: the 5 M prefix, or 2 M when 2 M <= reads < 5 M), d = fraglen_xcor.smooth_argmax,
#            writes the attempt record out/<srx>.a<k>.json and removes the reads file. No deadline.
# Reads (attempts 1, 2: the run with most reads; attempt 3: the next-largest run when there is one) come first from
# the SRA Open Data bucket on AWS (fastq-dump of spots 1..5 M of the same run, in S3_PARTS spot ranges in parallel,
# joined in spot order; read 1 = _1 of --split-files); ENA streaming is the fallback. A download that fails or gives
# fewer than 2 M reads goes back to the queue, due 1 h later, up to attempt 3 (agent row aq). The read names are
# replaced by the read index (the d computation uses record order only, never names).
# OUT, Q, AQ, RD, CLAIMS, ACLAIMS, PY, CLUSTER, DEADLINE can be set in the environment (probe runs; the Fir pool).
set -uo pipefail
W=${W:-/scratch/mforooz/epi4d_build/fraglen}
module load StdEnv/2023 python/3.11.5 bowtie2/2.5.4 samtools sra-toolkit/3.0.9 >/dev/null 2>&1
PY=${PY:-$W/venv/bin/python}; OUT=${OUT:-$W/out}; SRC=${SRC:-s3}; MODE=${MODE:-dl}
export PYTHONPATH=$W/code
IDX=${IDX:-/cvmfs/ref.mugqic/genomes/species/Homo_sapiens.GRCh38/genome/bowtie2_index/Homo_sapiens.GRCh38}
UA="epi4d-build/1.0 (academic research)"
NMAX=5000000; NMIN=2000000
CL=${CLUSTER:-nibi}
Q=${Q:-$W/state/queue.tsv}; LOCK=$Q.lock; [ "$Q" = $W/state/queue.tsv ] && LOCK=$W/state/queue.lock
AQ=${AQ:-$W/state/aq.tsv}; ALOCK=$AQ.lock; RD=${RD:-$W/reads}; mkdir -p $RD
CLAIMS=${CLAIMS:-$W/state/claims.log}; ACLAIMS=${ACLAIMS:-$W/state/aclaims.log}
DEADLINE=${DEADLINE:-1797926400}   # 2026-12-22 08:00 UTC
T0=$(date +%s); WALL=$((3 * 3600)); NCPU=${SLURM_CPUS_PER_TASK:-4}
ME="${SLURM_ARRAY_JOB_ID:-x}_${SLURM_ARRAY_TASK_ID:-0}"
echo "worker $ME mode $MODE on $(hostname) start $(date -u +%FT%TZ)"

claim() {  # prints "srx<TAB>attempt" of the first due unit and removes it from the queue; empty if none is due
  ( flock -w 600 9 || exit 1
    now=$(date +%s)
    n=$(awk -F'\t' -v t=$now '$3 <= t {print NR; exit}' $Q)
    [ -z "$n" ] && exit 0
    sed -n "${n}p" $Q | cut -f1,2
    sed -i "${n}d" $Q
  ) 9>$LOCK
}
aclaim() {  # prints the first line of the alignment queue and removes it; empty if the queue is empty
  ( flock -w 600 9 || exit 1
    [ -s $AQ ] || exit 0
    head -1 $AQ; sed -i 1d $AQ
  ) 9>$ALOCK
}
requeue() {  # srx next_attempt
  ( flock -w 600 9 && printf '%s\t%s\t%s\n' "$1" "$2" $(( $(date +%s) + 3600 )) >> $Q ) 9>$LOCK
}
record() {  # write the attempt record atomically: srx attempt run reads status reason d prefix ts ta tx bytes
  local f=$OUT/$1.a$2.json
  printf '{"srx":"%s","attempt":%s,"run":"%s","reads":%s,"status":"%s","reason":"%s","d":%s,"prefix":%s,"t_stream":%s,"t_align":%s,"t_xcor":%s,"bytes":%s,"src":"%s","cluster":"%s","worker":"%s","host":"%s","finished_utc":"%s"}\n' \
    "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" "${10}" "${11}" "${12}" "$src" "$CL" "$ME" "$(hostname)" "$(date -u +%FT%TZ)" > $f.tmp && mv $f.tmp $f
}
unit() {  # LAY L CLS RUN URL of unit $SRX, attempt $K
  row=$(awk -F'\t' -v s=$SRX 'NR==1{for(j=1;j<=NF;j++)h[$j]=j; next} $1==s{print $h["layout"]"|"$h["read_length"]"|"$h["cls"]"|"$h["runs"]"|"$h["run_reads"]"|"$h["url1"]; exit}' $W/tables/units.tsv)
  IFS='|' read -r LAY L CLS RUNS RREADS URLS <<< "$row"
  IFS=';' read -ra RA <<< "$RUNS"; IFS=';' read -ra UA_ <<< "$URLS"
  j=0; [ "$K" -ge 3 ] && [ ${#RA[@]} -gt 1 ] && j=1
  RUN=${RA[$j]:-}; URL=${UA_[$j]:-}
}

download() {  # first NMAX reads of read 1 of $RUN into $T/r1.fq; sets src n1 bytes why
  src=none; n1=0; bytes=0
  if [ "$SRC" = s3 ] && [ -n "$RUN" ]; then
    SU=https://sra-pub-run-odp.s3.amazonaws.com/sra/$RUN/$RUN; NP=${S3_PARTS:-4}; src_rc=0; pids=()
    for ((p = 0; p < NP; p++)); do
      timeout ${S3_TIMEOUT:-1800} fastq-dump -N $((p * NMAX / NP + 1)) -X $(((p + 1) * NMAX / NP)) --split-files \
        --skip-technical -O $T/s3/p$p $SU > $T/s3.p$p.log 2>&1 & pids+=($!)
    done
    for pid in "${pids[@]}"; do wait $pid || src_rc=$?; done
    if [ $src_rc -eq 0 ]; then
      for ((p = 0; p < NP; p++)); do cat $T/s3/p$p/${RUN}_1.fastq || src_rc=99; done > $T/s3/${RUN}_1.fastq
    fi
    if [ $src_rc -ne 0 ]; then   # e.g. a run shorter than NMAX spots: one dump of spots 1..NMAX
      rm -rf $T/s3
      timeout ${S3_TIMEOUT:-1800} fastq-dump -X $NMAX --split-files --skip-technical -O $T/s3 $SU > $T/s3.log 2>&1
      src_rc=$?
    fi
    if [ $src_rc -eq 0 ] && [ -s $T/s3/${RUN}_1.fastq ]; then
      mv $T/s3/${RUN}_1.fastq $T/r1.fq; src=s3
      n1=$(( $(wc -l < $T/r1.fq) / 4 )); bytes=$(stat -c %s $T/r1.fq); why="SRA dump gave $n1 reads"
    else
      echo "S3 dump failed rc=$src_rc: $(tail -1 $T/s3.log 2>/dev/null | cut -c1-150); ENA fallback"
    fi
    rm -rf $T/s3
  fi
  [ $src = s3 ] && return
  if [ -z "$URL" ]; then
    why="no ENA FASTQ URL for run $RUN"; return
  fi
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
}

nu=0
while :; do
  [ $nu -ge ${MAXUNITS:-1000000} ] && { echo "MAXUNITS reached; stop"; break; }; nu=$((nu + 1))
  [ -e $W/state/STOP_${SLURM_ARRAY_JOB_ID:-x} ] && { echo "stop file; stop"; break; }
  left=$(( WALL - ($(date +%s) - T0) ))
  if [ $MODE = dl ]; then
    [ $(date +%s) -ge $DEADLINE ] && { echo "download cutoff (ruling 36 as moved) reached; stop"; break; }
    [ $left -lt 1800 ] && { echo "less than 30 min left; stop"; break; }
    u=$(claim); [ -z "$u" ] && { echo "no unit due; stop $(date -u +%FT%TZ)"; break; }
    SRX=${u%%$'\t'*}; K=${u##*$'\t'}; unit
    echo "$(date -u +%FT%TZ) $ME claim $SRX attempt $K run $RUN" >> $CLAIMS
    echo "== dl $SRX attempt $K run $RUN $LAY L=$L $CLS $(date -u +%T)"
    T=${SLURM_TMPDIR:-/tmp}/$SRX.a$K; mkdir -p $T
    t0=$(date +%s); download; t1=$(date +%s)
    echo "STREAM src=$src reads=$n1 bytes=$bytes seconds=$((t1 - t0))"
    if [ $n1 -lt $NMIN ]; then
      record $SRX $K "$RUN" $n1 fail "$why" null null $((t1 - t0)) 0 0 $bytes
      [ $K -lt 3 ] && requeue $SRX $((K + 1))
      rm -rf $T; continue
    fi
    F=$RD/$SRX.a$K.fq.gz
    awk 'NR % 4 == 1 {print "@" (NR + 3) / 4; next} NR % 4 == 3 {print "+"; next} 1' $T/r1.fq | gzip -1 > $F.tmp \
      && mv $F.tmp $F || { echo "write of $F failed"; rm -f $F.tmp; requeue $SRX $K; rm -rf $T; continue; }
    ( flock -w 600 9 && printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $SRX $K "$RUN" $n1 $src $((t1 - t0)) $bytes >> $AQ ) 9>$ALOCK
    echo "SAVED $SRX $(stat -c %s $F) bytes total=$(( $(date +%s) - t0 ))"
    rm -rf $T
  else
    [ $left -lt 2400 ] && { echo "less than 40 min left; stop"; break; }
    a=$(aclaim); [ -z "$a" ] && { echo "alignment queue empty; stop $(date -u +%FT%TZ)"; break; }
    IFS=$'\t' read -r SRX K RUN n1 src tstream bytes <<< "$a"; unit
    echo "$(date -u +%FT%TZ) $ME aclaim $a" >> $ACLAIMS
    F=$RD/$SRX.a$K.fq.gz
    echo "== aln $SRX attempt $K run $RUN $LAY L=$L $CLS $(date -u +%T)"
    T=${SLURM_TMPDIR:-/tmp}/$SRX.a$K; mkdir -p $T
    t1=$(date +%s)
    TR=$(( L > 50 ? L - 50 : 0 ))
    bowtie2 -p $NCPU --reorder -3 $TR -x $IDX -U $F 2> $T/bt2.log | samtools view -b -o $T/r1.bam -
    brc=${PIPESTATUS[0]}
    t2=$(date +%s); tail -1 $T/bt2.log; echo "ALIGN seconds=$((t2 - t1)) rc=$brc"
    if [ $brc -ne 0 ]; then   # e.g. a colorspace or malformed FASTQ: the same reads fail again, so no retry
      tail -3 $T/bt2.log
      record $SRX $K "$RUN" $n1 alnfail "bowtie2 failed (exit $brc): $(grep -m1 -i 'error' $T/bt2.log | tr -d '\"\\' | cut -c1-120)" null null $tstream $((t2 - t1)) 0 $bytes
      rm -rf $T $F; continue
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
      record $SRX $K "$RUN" $n1 fail "alignment or cross-correlation error" null null $tstream $((t2 - t1)) $((t3 - t2)) $bytes
      [ $K -lt 3 ] && requeue $SRX $((K + 1))
    elif [ "$d" = null ]; then
      record $SRX $K "$RUN" $n1 nomax "route B: no local maximum" null $NS $tstream $((t2 - t1)) $((t3 - t2)) $bytes
    else
      record $SRX $K "$RUN" $n1 ok "route B, prefix $NS" $d $NS $tstream $((t2 - t1)) $((t3 - t2)) $bytes
    fi
    echo "DONE $SRX d=$d align=$((t2 - t1)) xcor=$((t3 - t2))"
    rm -rf $T $F
  fi
done
echo "end $(date -u +%FT%TZ)"
