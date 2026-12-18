#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_diagref
#SBATCH --cpus-per-task=40
#SBATCH --mem=160000M
#SBATCH --time=4:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_fresh/logs/diagref_%j.out
# FRESH.md, diagnosis only (not a verdict): SRX2156897 rescored against a reference that holds only the SRX's own
# reads. The ENCODE BAM ENCFF510IPL merges the SRX's run (flowcell H7BJ6ADXX) with two ENCODE FASTQs of flowcell
# H7A40ADXX that have no SRA run; reads of that flowcell are dropped. Same recipe, d table and options as fresh_pair.sbatch.
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 samtools >/dev/null 2>&1
C=$SCRATCH/epi4d_caonly; F=$SCRATCH/epi4d_fresh; PY=$C/venv/bin/python; D=$F/diagref
mkdir -p $D/bam $D/bw $D/out
[ -s $D/bam/ENCFF510IPL_srx.bam ] || { samtools view -@ 8 -h $F/data/bam/ENCFF510IPL.bam | awk '/^@/ || $1 !~ /:H7A40ADXX:/' | samtools view -@ 8 -b -o $D/bam/ENCFF510IPL_srx.bam - ; samtools index $D/bam/ENCFF510IPL_srx.bam; }
samtools idxstats $D/bam/ENCFF510IPL_srx.bam | awk '{s+=$3} END{print "kept records", s}'
ln -sf $F/data/bw/SRX2156897.bw $D/bw/SRX2156897.bw
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="enc_bam")c=i; print; next} $2=="SRX2156897"{$c="ENCFF510IPL_srx"; print}' OFS='\t' $F/work/fresh_pairs.tsv > $D/pairs.tsv
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2 NUMBA_CACHE_DIR=$F/tmp/numba
CHROMS=$(echo chr{1..22} chrX | tr ' ' ,)
$PY $F/code/build_pair.py --pair-tsv $D/pairs.tsv --srx SRX2156897 --data $D --out $D/out --chroms $CHROMS --tag diagref \
    --enc-fraglen $F/work/enc_fraglen_fresh.tsv --assay-fraglen $C/work/enc_fraglen_by_target.tsv --no-est \
    --variants center,random,localp1 --mapq-mask-dir $C/mapq/masks_final --d-table $F/work/dtable_fresh.tsv
$PY $F/code/metrics.py $D/out/SRX2156897.diagref.npz --ref-dir $C/data/ref --out $D/out/SRX2156897.diagref.metrics.tsv
rm -f $D/out/SRX2156897.diagref.npz
echo "end $(date)"
