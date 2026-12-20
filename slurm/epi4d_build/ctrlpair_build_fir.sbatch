#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_ctrlpair
#SBATCH --cpus-per-task=30
#SBATCH --mem=120000M
#SBATCH --time=5:00:00
#SBATCH --gres=none
#SBATCH --requeue
#SBATCH --output=/scratch/mforooz/epi4d_build/converter/logs/ctrlpair_%A_%a.out
# Pilot control pairs (requirement (d)): download the ENCODE BAM, the ChIP-Atlas bigWig and bed05 of one pair, build
# it with build_pair.py exactly as matefix_pair.sbatch did (frozen recipe; --knee-span --mate-aware --mapq-mask-dir;
# d from the d table), then score the frozen control rule (ruling 34).
# env: CODE; W (= .../converter/ctrlpairs); pair table $W/tables/pilot_control_pairs.tsv; d table $W/tables/dtable.tsv
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 samtools >/dev/null 2>&1
PY=/scratch/mforooz/epi4d_caonly/venv/bin/python; REF=/scratch/mforooz/epi4d_build/ref
P=$W/tables/pilot_control_pairs.tsv
SRX=$(awk -F'\t' -v i=$((SLURM_ARRAY_TASK_ID+2)) 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR==i{print $h["srx"]}' $P)
BAM=$(awk -F'\t' -v i=$((SLURM_ARRAY_TASK_ID+2)) 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR==i{print $h["enc_bam"]}' $P)
UA="epi4d-build/1.0 (academic research; calibration pairs)"
mkdir -p $W/data/bam $W/data/bw $W/data/peaks $W/out
get() { [ -s "$2" ] || { for k in 1 2 3 4 5; do curl -sSfL --retry 5 -C - -A "$UA" -o "$2.part" "$1" && break; sleep 20; done; mv "$2.part" "$2"; }; }
echo "start $(date -u +%FT%TZ) $(hostname) $SRX $BAM"
t0=$(date +%s)
get https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/$SRX.bw $W/data/bw/$SRX.bw
get https://chip-atlas.dbcls.jp/data/hg38/eachData/bed05/$SRX.05.bed $W/data/peaks/$SRX.05.bed
get https://www.encodeproject.org/files/$BAM/@@download/$BAM.bam $W/data/bam/$BAM.bam
[ -s $W/data/bam/$BAM.bam.bai ] || samtools index -@ 8 $W/data/bam/$BAM.bam
echo "downloaded in $(( $(date +%s)-t0 )) s"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2 NUMBA_CACHE_DIR=$W/tmp/numba_$SLURM_ARRAY_TASK_ID
CHROMS=$(echo chr{1..22} chrX | tr ' ' ,)
[ -s $W/out/$SRX.ctrl.npz ] || $PY $CODE/tools/epi4d_build/frozen/build_pair.py --pair-tsv $P --srx $SRX --data $W/data \
    --out $W/out --chroms $CHROMS --tag ctrl --assay-fraglen $CODE/tools/epi4d_build/frozen/enc_fraglen_by_target.tsv \
    --no-est --variants center,random,localp1 --mapq-mask-dir $REF/masks --d-table $W/tables/dtable.tsv --knee-span --mate-aware
$PY $CODE/tools/epi4d_build/control_rule.py $W/out/$SRX.ctrl.npz $W/out/$SRX.ctrl.json --ref-dir $REF/qc \
    --out /scratch/mforooz/epi4d_build/converter/control/$SRX.json
echo "end $(date -u +%FT%TZ)"
