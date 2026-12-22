#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=t434_fill_named
#SBATCH --array=0-9%5
#SBATCH --cpus-per-task=4
#SBATCH --mem=8000M
#SBATCH --time=4:00:00
#SBATCH --output=/scratch/mforooz/t434_fetch/fill_named_%A_%a.out
# t434 widened scope (MANIFEST_GAPS.tsv, training rows, source_role = named): stage each NAMED
# experiment's own released ENCODE4 alignments, unfiltered and filtered, per replicate, into a
# SEPARATE tree (work_fetch). The existing work/ run dirs are never touched: those pooled
# measurements came from our FASTQ alignment and their BAMs were not kept (keep_bam 0), so this
# stages the whole experiment from ENCODE's alignment and the views decide later which tree wins.
# Rows 0-8: DNase, 3.0.0-alpha.2. Row 9: C25M22 H3K4me3 ENCSR539TKY, ChIP route, 1.6.1, BOTH
# replicates (the build used replicate 1 only), into work/ (coordinator: take it whole from ENCODE).
set -uo pipefail
module load StdEnv/2023 gcc/12.3 samtools/1.20 python/3.11.5 2>/dev/null
cd /project/def-maxwl/mforooz/onion_kit/T434C23b || exit 3
SPECS=("394 dnase 3.0.0-alpha.2 /scratch/mforooz/onion/work_fetch" "389 dnase 3.0.0-alpha.2 /scratch/mforooz/onion/work_fetch" "232 dnase 3.0.0-alpha.2 /scratch/mforooz/onion/work_fetch"
       "337 dnase 3.0.0-alpha.2 /scratch/mforooz/onion/work_fetch" "387 dnase 3.0.0-alpha.2 /scratch/mforooz/onion/work_fetch" "384 dnase 3.0.0-alpha.2 /scratch/mforooz/onion/work_fetch"
       "391 dnase 3.0.0-alpha.2 /scratch/mforooz/onion/work_fetch" "395 dnase 3.0.0-alpha.2 /scratch/mforooz/onion/work_fetch" "216 dnase 3.0.0-alpha.2 /scratch/mforooz/onion/work_fetch"
       "117 chip 1.6.1 /scratch/mforooz/onion/work")
set -- ${SPECS[$SLURM_ARRAY_TASK_ID]}
echo "[fill_named] task $SLURM_ARRAY_TASK_ID row $1 pipeline $2 version $3"
python3 tools/onion_data/stage_published_bams.py \
  --build-list /project/def-maxwl/mforooz/ONION/eic/build_list.tsv --row "$1" \
  --work "$4" --pipeline "$2" --pipeline-version "$3"
rc=$?; echo "[fill_named] row $1 exit=$rc"; exit "$rc"
