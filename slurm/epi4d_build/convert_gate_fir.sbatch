#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_conv_gate
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=1:30:00
#SBATCH --gres=none
#SBATCH --requeue
#SBATCH --output=/scratch/mforooz/epi4d_build/converter/logs/gate_%A_%a.out
# Step D1 gate (BUILD_PLAN.md section 4): convert the 15 spent MATEFIX pairs with convert.py and compare with
# build_pair.py track 3 in /scratch/mforooz/epi4d_matefix/npz (read only).
# env: CODE (dir holding tools/epi4d_build), LIST (lines: srx bw assay layout read_length d)
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
PY=/scratch/mforooz/epi4d_caonly/venv/bin/python
W=/scratch/mforooz/epi4d_build/converter; MF=/scratch/mforooz/epi4d_matefix/npz
read -r SRX BW ASSAY LAYOUT RL D < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST")
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 NUMBA_CACHE_DIR=$W/tmp/numba_$SLURM_ARRAY_TASK_ID
mkdir -p $W/gate
echo "start $(date) $(hostname) $SRX $ASSAY $LAYOUT L0=$RL d=$D"
/usr/bin/time -v $PY $CODE/tools/epi4d_build/convert.py $BW $W/gate/$SRX.npz --assay $ASSAY --layout $LAYOUT \
    --read-length $RL --d $D --mask-dir /scratch/mforooz/epi4d_build/ref/masks --extra-meta "{\"srx\": \"$SRX\"}" 2> $W/gate/$SRX.time
$PY $CODE/tools/epi4d_build/gate_d1.py $W/gate/$SRX.npz $W/gate/$SRX.json $MF/$SRX.npz $MF/$SRX.json $W/gate/$SRX.gate.json
grep -E "Maximum resident|Elapsed" $W/gate/$SRX.time
echo "end $(date)"
