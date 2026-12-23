#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=e4redo_dn_sra2fq
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000M
#SBATCH --time=6:00:00
#SBATCH --tmp=200G
#SBATCH --output=/scratch/mforooz/epi4d_build/encode_redo/dnase/logs/sra2fq_%j.out
# .sra (hardlinked in encode_redo/in/<unit>/, read only) -> fastq.gz in encode_redo/dnase/fq/<unit>/, one unit after another.
# Check: spots written == read_count of the unit table (all runs). Marker: fq/<unit>/convert.ok
# Node-local FASTQs are left in SLURM_TMPDIR (cleaned by SLURM at job end).
#   sbatch sra2fq.sbatch <unit> [<unit> ...]
set -u
module load StdEnv/2023 sra-toolkit/3.0.9 >/dev/null 2>&1
R=/scratch/mforooz/epi4d_build/encode_redo; T=$R/meta/g_units.tsv
for U in "$@"; do
  O=$R/dnase/fq/$U; mkdir -p $O; [ -f $O/convert.ok ] && { echo "skip $U"; continue; }
  line=$(awk -F"\t" -v u=$U "\$1==u" $T); LAY=$(echo "$line"|cut -f6); RUNS=$(echo "$line"|cut -f8); RC=$(echo "$line"|cut -f9)
  W=$SLURM_TMPDIR/$U; mkdir -p $W; T0=$(date +%s); n=0; ok=1
  for r in ${RUNS//;/ }; do
    fasterq-dump --split-3 -e 8 -t $W/tmp -O $W $R/in/$U/$r.sra || ok=0
    if [ $LAY = PE ]; then
      a=$(( $(wc -l < $W/${r}_1.fastq)/4 )); b=$(( $(wc -l < $W/${r}_2.fastq)/4 )); [ $a = $b ] || ok=0; n=$((n+a))
      pigz -p 8 -c $W/${r}_1.fastq > $O/${r}_1.fastq.gz; pigz -p 8 -c $W/${r}_2.fastq > $O/${r}_2.fastq.gz
    else
      f=$W/$r.fastq; [ -f $f ] || f=$W/${r}_1.fastq
      a=$(( $(wc -l < $f)/4 )); n=$((n+a)); pigz -p 8 -c $f > $O/$r.fastq.gz
    fi
  done
  echo "UNIT $U layout=$LAY spots=$n read_count=$RC secs=$(( $(date +%s)-T0 ))"
  if [ $ok = 1 ] && [ $n = $RC ]; then date -u +%FT%TZ > $O/convert.ok; else echo "spots $n vs $RC ok=$ok" > $O/convert.failed; fi
done
