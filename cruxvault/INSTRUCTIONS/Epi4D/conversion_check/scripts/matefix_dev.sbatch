#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_matefix_dev
#SBATCH --cpus-per-task=12
#SBATCH --mem=48000M
#SBATCH --time=2:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_matefix/logs/dev_%A_%a.out
# MATEFIX.md section 3. Mate-aware design candidates on one spent paired-end pair, chr1, chr8, chr21 (matefix_dev.py).
# env: JOBS = srcdet build job file; LIST = file of SRX, one per array index
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
C=$SCRATCH/epi4d_caonly; S=$SCRATCH/epi4d_srcdet; MF=$SCRATCH/epi4d_matefix; PY=$C/venv/bin/python
SRX=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST")
DATA=$(awk -v s=$SRX '$3==s{print $4}' "$JOBS")
BAM=$DATA/bam/$($PY -c "import json,sys;print(json.load(open(sys.argv[1]))['enc_bam'])" $S/npz/$SRX.json).bam
mkdir -p $MF/dev
echo "start $(date) $(hostname) srx=$SRX"
export NUMBA_CACHE_DIR=$MF/tmp/numba PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2
[ -s $MF/dev/$SRX.dev.tsv ] || $PY $MF/code/matefix_dev.py $S/npz/$SRX.json $S/npz/$SRX.npz --bam $BAM --bw $DATA/bw/$SRX.bw \
    --mask-dir $C/mapq/masks_final --ref-dir $C/data/ref --out $MF/dev/$SRX.dev.tsv --feat $S/feat/$SRX.feat.npz
echo "end $(date)"
