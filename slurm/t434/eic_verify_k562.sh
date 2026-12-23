#!/bin/bash
#SBATCH --job-name=eick562
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=8
#SBATCH --mem=32000M
#SBATCH --time=02:00:00
#SBATCH --output=%x.%j.out
# C24M02 identity (eic_verify_identity.sh, in-line) plus the adrenal BAM diagnosis, one job.
# Args: <code dir> <out dir> <candidates tsv> <synapse> <tag> <adrenal dir>
exec 2>&1
set -euo pipefail
CODE=$1; OUT=$2; CAND=$3; SYN=$4; TAG=$5; ADR=$6
module load python/3.10.13 scipy-stack samtools/1.20 bedtools/2.31.0
python -m venv --system-site-packages "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q h5py
cd "$CODE"
bash "$CODE/eic_verify_bamdiag.sh" "$OUT/bamdiag_C02M02" "$ADR/ENCFF730MFU.bam" "$ADR/ENCFF013QBP.bam" &
i=0
while IFS= read -r line; do
  i=$((i + 1)); [ "$i" -eq 1 ] && continue
  f="$SLURM_TMPDIR/cand$i.tsv"; head -1 "$CAND" > "$f"; printf '%s\n' "$line" >> "$f"
  /usr/bin/time -v python eic_verify.py identity --candidates "$f" --synapse "$SYN" --chrom chr21 \
      --cap --save-arrays --blacklist "$CODE/hg38.blacklist.bed.gz" --tag "$TAG.$i" --out "$OUT" \
      > "$OUT/identity.$TAG.$i.log" 2>&1 &
done < "$CAND"
wait
head -1 "$OUT/identity.$TAG.2.tsv" > "$OUT/identity.$TAG.tsv"
for t in "$OUT"/identity."$TAG".[0-9]*.tsv; do tail -n +2 "$t" >> "$OUT/identity.$TAG.tsv"; done
