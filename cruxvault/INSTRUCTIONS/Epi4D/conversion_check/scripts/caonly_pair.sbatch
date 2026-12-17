#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_caonly_pair
#SBATCH --cpus-per-task=30
#SBATCH --mem=120000M
#SBATCH --time=8:00:00
#SBATCH --array=0-3
#SBATCH --output=/scratch/mforooz/epi4d_caonly/logs/pair_%A_%a.out
# One ChIP-Atlas-only experiment per task, scored as the development pairs were genome-wide (pair.sbatch,
# runall.sh tag genome): build_pair.py --no-est --variants center,random,localp1, then metrics.py.
# 30 CPUs only carry the 120 GB (Fir: 4000 MB per core); the code itself uses about 2.
# The BAM is our own reference (caonly_align.sbatch), so there is no ENCODE QC fragment length: build_pair.py
# falls back to its own strand cross-correlation of the BAM (no --enc-fraglen; METHODS.md section 6, pilot).
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
W=$SCRATCH/epi4d_caonly; PY=$W/venv/bin/python; P=$W/code/caonly_pairs.tsv; TAG=heldout_caonly
CHROMS=$(echo chr{1..22} chrX | tr ' ' ,)
SRX=$(awk -F'\t' -v i=$((SLURM_ARRAY_TASK_ID+2)) 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR==i{print $h["srx"]}' $P)
echo "start $(date) $(hostname) task=$SLURM_ARRAY_TASK_ID srx=$SRX tag=$TAG"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2
# chromosome names and lengths: BAM header (bowtie2 index) against the ChIP-Atlas bigWig, chr1-22 and chrX
$PY - "$W/data/bam/$SRX.ref.bam" "$W/data/bw/$SRX.bw" "$CHROMS" <<'EOF'
import sys, pysam, pyBigWig
b = pysam.AlignmentFile(sys.argv[1]); w = pyBigWig.open(sys.argv[2]).chroms()
bad = [(c, b.get_reference_length(c), w.get(c)) for c in sys.argv[3].split(",") if b.get_reference_length(c) != w.get(c)]
print("CHROMCHECK", "ok 23 of 23" if not bad else f"MISMATCH {bad}")
sys.exit(1 if bad else 0)
EOF
$PY $W/code/build_pair.py --pair-tsv $P --srx $SRX --data $W/data --out $W/out --chroms $CHROMS --tag $TAG \
    --assay-fraglen $W/code/enc_fraglen_by_target.tsv --no-est --variants center,random,localp1
[ -s $W/out/$SRX.$TAG.metrics.tsv ] || $PY $W/code/metrics.py $W/out/$SRX.$TAG.npz --ref-dir $W/data/ref --out $W/out/$SRX.$TAG.metrics.tsv
echo "end $(date)"
