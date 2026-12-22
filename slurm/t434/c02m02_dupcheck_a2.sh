#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=t434_c02m02_dupsA2
#SBATCH --array=0
#SBATCH --cpus-per-task=8
#SBATCH --mem=150000M
#SBATCH --time=1-00:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/t434_fetch/c02m02_dupsA2_%A_%a.out
# t434, C02M02 (ENCSR191FOV): is the 17% parity excess duplicates? ENCFF730MFU carries NO 0x400
# flags (0 of its first 3,000,000 records; the 2018 ENCSR921NMD file flags 42.6% there).
# Task 0 (a): MarkDuplicates on ENCFF730MFU with the DNase pipeline's own settings (mate cigar,
#   then MarkDuplicatesWithMateCigar, MINIMUM_DISTANCE 300, the pipeline's read-name regex):
#   records, duplicate-flagged records, the Picard metrics. The marked BAM is KEPT as
#   rep1.filtered.dupmarked_here.bam, so base can use it if the duplicate fraction is substantial.
# Task 1 (b): the merged, name-sorted parents through the FULL DNase filter (align_views
#   dnase_filter_command, min_mapq 10, duplicate marking included): records and non-duplicate
#   records of nuclear.bam. Picard heap 58G (the job has 150 GB) for MarkDuplicates.
set -uo pipefail
module load StdEnv/2023 gcc/12.3 samtools/1.20 apptainer/1.3.5 2>/dev/null
SIF=/project/def-maxwl/mforooz/ONION/pipelines/dnase/dnase-seq-pipeline_v3.0.0.sif
NUC=/scratch/mforooz/onion/pipelines/dnase/refs/nuclear_chroms.txt
D=/scratch/mforooz/onion/work/ENCSR191FOV/base
T=$SLURM_TMPDIR/dup$SLURM_ARRAY_TASK_ID; mkdir -p "$T"
RX="'[a-zA-Z0-9]+:[0-9]+:[a-zA-Z0-9]+:[0-9]+:([0-9]+):([0-9]+):([0-9]+).*'"
MARK="java -Xmx58G -XX:ParallelGCThreads=1 -jar \$(which picard.jar) MarkDuplicatesWithMateCigar INPUT=mate_cigar.bam OUTPUT=marked.bam METRICS_FILE=MarkDuplicates.picard ASSUME_SORTED=true MINIMUM_DISTANCE=300 READ_NAME_REGEX=$RX VALIDATION_STRINGENCY=SILENT"
MC="java -Xmx20G -jar \$(which picard.jar) RevertOriginalBaseQualitiesAndAddMateCigar OUTPUT=mate_cigar.bam RESTORE_ORIGINAL_QUALITIES=false VALIDATION_STRINGENCY=SILENT MAX_RECORDS_TO_EXAMINE=0"
if [ "$SLURM_ARRAY_TASK_ID" = 0 ]; then
  # RERUN of (a): RevertOriginalBaseQualitiesAndAddMateCigar refused ENCFF730MFU ("Missing first
  # read of pair": the filtered file holds mates whose partner was filtered away), so the mate-cigar
  # step cannot run on it. Classic Picard MarkDuplicates on the coordinate-sorted file, with the
  # pipeline's read-name regex, marks the same kind of duplicates without needing both mates.
  CMD="cd $T && java -Xmx58G -XX:ParallelGCThreads=1 -jar \$(which picard.jar) MarkDuplicates INPUT=$D/rep1.filtered.bam OUTPUT=marked.bam METRICS_FILE=MarkDuplicates.picard ASSUME_SORT_ORDER=coordinate READ_NAME_REGEX=$RX VALIDATION_STRINGENCY=SILENT && echo RECORDS \$(samtools view -c -@ 8 marked.bam) DUPFLAGGED \$(samtools view -c -f 1024 -@ 8 marked.bam) && grep -A2 '^LIBRARY' MarkDuplicates.picard && cp marked.bam $D/rep1.filtered.dupmarked_here.bam.tmp && mv $D/rep1.filtered.dupmarked_here.bam.tmp $D/rep1.filtered.dupmarked_here.bam"
else
  CMD="cd $T && python3 \$(which filter_reads.py) $D/rep1.unfiltered.merged_parity_failed.bam flagged.bam $NUC --min_mapq 10 && samtools sort -@ 8 -m 4G flagged.bam > sorted.bam && rm -f flagged.bam && $MC INPUT=sorted.bam && rm -f sorted.bam && $MARK && rm -f mate_cigar.bam && samtools view -F 512 -h -b -@ 8 marked.bam > q.bam && rm -f marked.bam && samtools view -F 4096 -h -b -@ 8 q.bam > nuclear.bam && rm -f q.bam && echo RECORDS \$(samtools view -c -@ 8 nuclear.bam) NONDUP \$(samtools view -c -F 1024 -@ 8 nuclear.bam) && grep -A2 '^LIBRARY' MarkDuplicates.picard"
fi
apptainer exec --cleanenv -B /scratch -B /project -B "$SLURM_TMPDIR" --pwd "$T" "$SIF" bash -o pipefail -c "$CMD"
rc=$?; echo "[dups] task $SLURM_ARRAY_TASK_ID exit=$rc"; exit "$rc"
