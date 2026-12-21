#!/bin/bash
#SBATCH --job-name=epi4d_cp1b
#SBATCH -A compbio-lab
#SBATCH -p compbio-lab-long
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=1:30:00
#SBATCH --requeue
#SBATCH --output=/project/compbio-lab/mfa76/epi4d_build/converter/logs/cp1b_%A_%a.out
# CP1b (BUILD_PLAN.md section 2): the 5 calibration tracks converted in the Solar environment; their array hashes are
# compared with the Fir outputs of the D1 gate. env: CODE, LIST (lines: srx assay layout read_length d)
exec 2>&1
set -euo pipefail
PY=/project/compbio-lab/mfa76/envs/epi4d_conv/bin/python
W=/project/compbio-lab/mfa76/epi4d_build/converter; REF=/project/compbio-lab/mfa76/epi4d_build/ref
read -r SRX ASSAY LAYOUT RL D < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST")
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 NUMBA_CACHE_DIR=$W/tmp/numba_cp1b_$SLURM_ARRAY_TASK_ID
mkdir -p $W/cp1b
echo "start $(date -u +%FT%TZ) $(hostname) $SRX"
/usr/bin/time -v $PY $CODE/tools/epi4d_build/convert.py $W/calib/$SRX.bw $W/cp1b/$SRX.npz --assay $ASSAY --layout $LAYOUT \
    --read-length $RL --d $D --mask-dir $REF/masks --extra-meta "{\"srx\": \"$SRX\", \"cluster\": \"solar\"}" 2> $W/cp1b/$SRX.time
grep -E "Maximum resident|Elapsed" $W/cp1b/$SRX.time
$PY $CODE/tools/epi4d_build/array_hashes.py $W/cp1b/$SRX.hashes.tsv $W/cp1b/$SRX.npz
echo "end $(date -u +%FT%TZ)"
