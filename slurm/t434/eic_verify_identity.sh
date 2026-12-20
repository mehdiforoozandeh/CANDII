#!/bin/bash
#SBATCH --job-name=eicident
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=04:00:00
#SBATCH --output=%x.%j.out
# Identity test from read-level candidates: one eic_verify.py identity process per candidate row,
# in parallel. Args: <code dir> <out dir> <candidates tsv> <synapse> <tag>
exec 2>&1
set -euo pipefail
CODE=$1; OUT=$2; CAND=$3; SYN=$4; TAG=$5
module load python/3.10.13 scipy-stack samtools/1.20 bedtools/2.31.0
python -m venv --system-site-packages "$SLURM_TMPDIR/venv"
source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q h5py
cd "$CODE"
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
