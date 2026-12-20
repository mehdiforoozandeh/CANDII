#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_srcdet_feat
#SBATCH --cpus-per-task=12
#SBATCH --mem=48000M
#SBATCH --time=1:30:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_srcdet/logs/feat_%A_%a.out
# SOURCE_DETECTION.md. Window and chromosome features of one pair (srcdet_features.py), with the depth-matched
# references from the reference BAM.
# env: JOBS = the build job file (line = array index; columns 3 and 4: SRX, data dir); NPZDIR; FEATDIR
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
C=$SCRATCH/epi4d_caonly; S=$SCRATCH/epi4d_srcdet; PY=$C/venv/bin/python
read -r P ENCFL SRX DATA DTABLE < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$JOBS")
BAM=$DATA/bam/$($PY -c "import json,sys;print(json.load(open(sys.argv[1]))['enc_bam'])" $NPZDIR/$SRX.json).bam
mkdir -p $FEATDIR
echo "start $(date) $(hostname) srx=$SRX bam=$BAM"
export NUMBA_CACHE_DIR=$S/tmp/numba
[ -s $FEATDIR/$SRX.feat.npz ] || $PY $S/code/srcdet_features.py $NPZDIR/$SRX.npz $NPZDIR/$SRX.json \
    --ref-dir $C/data/ref --mask-dir $C/mapq/masks_final --bam $BAM --out $FEATDIR/$SRX.feat.npz
echo "end $(date)"
