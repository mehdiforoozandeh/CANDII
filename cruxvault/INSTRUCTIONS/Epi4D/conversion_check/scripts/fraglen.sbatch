#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=fraglen
#SBATCH --time=2:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_fraglen/logs/%x_%A_%a.out
# FRAGLEN.md. One array task per row of fraglen_experiments.tsv (0-13), or of $TABLE (fraglen_experiments_calib.tsv, 0-35).
#   MODE=bam   : fraglen_xcor.py on the reference BAM (truth check), then fraglen_bw.py on the bigWig (route A)
#   MODE=fastq : route B: stream the first NMAX reads of read 1 from ENA, bowtie2 (trimmed to 50 bp, as the
#                ENCODE cross-correlation step), fraglen_fastq.py at N = 0.5, 1, 2, 5 M; PE: 1 M pairs for the insert
# usage: MODE=bam   sbatch --array=0-13 -c 4  --mem=32000M fraglen.sbatch
#        MODE=fastq sbatch --array=0-13 -c 16 --mem=64000M fraglen.sbatch
set -uo pipefail
W=/scratch/mforooz/epi4d_fraglen; C=/scratch/mforooz/epi4d_caonly
module load StdEnv/2023 python/3.11.5 bowtie2/2.5.4 samtools
source $C/venv/bin/activate
export PYTHONPATH=$W/code NUMBA_CACHE_DIR=$W/tmp/numba
cd $W
row=$(awk -F'\t' -v i=$((SLURM_ARRAY_TASK_ID + 2)) 'NR==1{for(j=1;j<=NF;j++)h[$j]=j} NR==i{print $h["srx"]"|"$h["layout"]"|"$h["read_length"]"|"$h["bam"]"|"$h["cls"]"|"$h["url1"]"|"$h["url2"]"|"$h["run"]}' ${TABLE:-code/fraglen_experiments.tsv})
IFS='|' read -r SRX LAY L BAM CLS URL1 URL2 RUN <<< "$row"   # '|', not tab: read merges empty tab-separated fields
echo "task $SLURM_ARRAY_TASK_ID: $SRX $LAY L=$L $BAM $CLS $RUN $(date)"
mkdir -p out tmp/numba

if [ "$MODE" = bam ]; then
  [ -s out/$SRX.bam_xcor.json ] || /usr/bin/time -v python code/fraglen_xcor.py $C/data/bam/$BAM.bam $LAY $L $CLS out/$SRX.bam_xcor.json 2> >(tail -25 >&2)
  [ -s out/$SRX.bw.json ] || /usr/bin/time -v python code/fraglen_bw.py $C/data/bw/$SRX.bw $L $CLS out/$SRX.bw.json 2> >(tail -25 >&2)
fi

if [ "$MODE" = fastq ]; then
  NMAX=5000000; T=$SLURM_TMPDIR
  IDX=/cvmfs/ref.mugqic/genomes/species/Homo_sapiens.GRCh38/genome/bowtie2_index/Homo_sapiens.GRCh38
  t0=$(date +%s)
  # curl stops at the first write error after head has its reads; it writes the bytes received to stderr
  (trap '' PIPE; curl -s --retry 3 -A "epi4d-conversion-check/0.1 (research script)" -w '%{stderr}%{size_download}' "$URL1" 2> $T/bytes1 | gzip -dc 2>/dev/null | head -n $((4 * NMAX)) > $T/r1.fq)
  t1=$(date +%s); n1=$(( $(wc -l < $T/r1.fq) / 4 ))
  echo "STREAM r1 reads=$n1 bytes=$(cat $T/bytes1) seconds=$((t1 - t0))"
  if [ $n1 -lt $NMAX ] && [ -n "$RUN" ] && ls $C/fastq/${RUN}*.fastq.gz >/dev/null 2>&1; then
    f=$(ls $C/fastq/${RUN}*.fastq.gz | head -1); echo "STREAM short; local fallback $f"
    zcat $f | head -n $((4 * NMAX)) > $T/r1.fq; n1=$(( $(wc -l < $T/r1.fq) / 4 ))
  fi
  TR=$(( L > 50 ? L - 50 : 0 ))
  bowtie2 -p 16 --reorder -3 $TR -x $IDX -U $T/r1.fq 2> $T/bt2.log | samtools view -b -o $T/r1.bam -
  t2=$(date +%s); tail -6 $T/bt2.log; echo "ALIGN r1 seconds=$((t2 - t1))"
  PAIRARG=""
  if [ "$LAY" = PE ]; then
    (trap '' PIPE; curl -s --retry 3 -A "epi4d-conversion-check/0.1 (research script)" -w '%{stderr}%{size_download}' "$URL2" 2> $T/bytes2 | gzip -dc 2>/dev/null | head -n 4000000 > $T/r2.fq)
    head -n 4000000 $T/r1.fq > $T/r1m.fq
    echo "STREAM r2 reads=$(( $(wc -l < $T/r2.fq) / 4 )) bytes=$(cat $T/bytes2)"
    bowtie2 -p 16 -X 2000 --no-mixed --no-discordant -x $IDX -1 $T/r1m.fq -2 $T/r2.fq 2> $T/bt2pe.log | samtools view -b -o $T/pe.bam -
    tail -4 $T/bt2pe.log; PAIRARG=$T/pe.bam
  fi
  t3=$(date +%s)
  # NS: default the four prefix sizes; NS=5000000,h5000000 (second run) adds the two halves of the 5 M reads
  python code/fraglen_fastq.py $T/r1.bam $(( L < 50 ? L : 50 )) $CLS ${NS:-500000,1000000,2000000,5000000} out/$SRX.${OUTTAG:-fastq}.json $PAIRARG
  t4=$(date +%s); echo "PY seconds=$((t4 - t3)) TOTAL seconds=$((t4 - t0))"
fi
echo "end $(date)"
