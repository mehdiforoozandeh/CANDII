#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fraglen_probe
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=12000M
#SBATCH --gres=none
# Reproduce the old alignment step (uncompressed FASTQ with original names in SLURM_TMPDIR, bowtie2 -p 4 -3 TR) on one
# experiment that failed with a silent bowtie2 exit 1; print the full bowtie2 log and peak memory.
module load StdEnv/2023 bowtie2/2.5.4 samtools sra-toolkit/3.0.9 >/dev/null 2>&1
IDX=/cvmfs/ref.mugqic/genomes/species/Homo_sapiens.GRCh38/genome/bowtie2_index/Homo_sapiens.GRCh38
read -r SRX RUN L <<< "$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" $LIST)"
T=$SLURM_TMPDIR/x; mkdir -p $T; df -h $SLURM_TMPDIR | tail -1
echo "== $SRX $RUN L=$L"
fastq-dump -X 5000000 --split-files --skip-technical -O $T https://sra-pub-run-odp.s3.amazonaws.com/sra/$RUN/$RUN >/dev/null 2>&1
ls -la $T; TR=$(( L > 50 ? L - 50 : 0 ))
/usr/bin/time -v bowtie2 -p 4 --reorder -3 $TR -x $IDX -U $T/${RUN}_1.fastq 2> $T/bt2.log | samtools view -b -o $T/r1.bam -
echo "rc=${PIPESTATUS[0]}"; grep -v "^\s*$" $T/bt2.log | tail -30
