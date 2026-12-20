#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_caonly_refs
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000M
#SBATCH --time=2:00:00
#SBATCH --output=/scratch/mforooz/epi4d_caonly/logs/refs_%j.out
# The mask files of METHODS.md section 7, from the same URLs as download.sbatch: Umap k36, k50, k100
# (k by read length: 36 -> k36, 51 and 75 -> k50, 150 -> k100) and the ENCODE exclusion list ENCFF356LFX.
exec 2>&1
set -euo pipefail
R=$SCRATCH/epi4d_caonly/data/ref; mkdir -p $R
UA="epi4d-conversion-check/0.1 (research script)"   # as download.sbatch; ENCODE answers 405 to other agents
get() { [ -s "$2" ] || { curl -sSfL --retry 5 -A "$UA" -o "$2.part" "$1" && mv "$2.part" "$2"; }; }
for k in 36 50 100; do get https://bismap.hoffmanlab.org/raw/hg38/k$k.umap.bed.gz $R/k$k.umap.bed.gz; done
get https://www.encodeproject.org/files/ENCFF356LFX/@@download/ENCFF356LFX.bed.gz $R/exclusion_ENCFF356LFX.bed.gz
md5sum $R/*.gz; ls -l $R
