#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_matefix_cause
#SBATCH --cpus-per-task=12
#SBATCH --mem=48000M
#SBATCH --time=2:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_matefix/logs/cause_%A_%a.out
# MATEFIX.md section 2. Cause-test arms of one spent pair (matefix_cause.py), on the windows of its feature file.
# env: JOBS = srcdet build job file (columns 3 and 4: SRX, data dir); LIST = file of SRX, one per array index
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
C=$SCRATCH/epi4d_caonly; S=$SCRATCH/epi4d_srcdet; MF=$SCRATCH/epi4d_matefix; PY=$C/venv/bin/python
SRX=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST")
DATA=$(awk -v s=$SRX '$3==s{print $4}' "$JOBS")
BAM=$DATA/bam/$($PY -c "import json,sys;print(json.load(open(sys.argv[1]))['enc_bam'])" $S/npz/$SRX.json).bam
mkdir -p $MF/cause
echo "start $(date) $(hostname) srx=$SRX bam=$BAM"
export NUMBA_CACHE_DIR=$MF/tmp/numba PYTHONUNBUFFERED=1
[ -s $MF/cause/$SRX.cause.npz ] || $PY $MF/code/matefix_cause.py $S/npz/$SRX.json $S/feat/$SRX.feat.npz \
    --bam $BAM --mask-dir $C/mapq/masks_final --out $MF/cause/$SRX.cause.npz
echo "end $(date)"
