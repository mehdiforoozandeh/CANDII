#!/bin/bash
#SBATCH --job-name=epi4d_cp1b_nibi
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=1:00:00
#SBATCH --requeue
#SBATCH --array=0-4
#SBATCH --output=/scratch/mforooz/epi4d_build/converter/logs/cp1b_%A_%a.out
# CP1b on Nibi (BUILD_PLAN.md section 2; PI decision 2026-12-20: Solar's mirror tracks are converted on Nibi): the 5
# calibration tracks of the Solar CP1b, converted with the Nibi environment (fraglen venv: numpy 2.4.2, numba 0.65.1,
# pyBigWig 0.3.25, the versions of the Fir venv) and the masks copied in H0; array hashes are compared with Fir.
# Nibi compute nodes have no /usr/bin/time: time and peak memory come from the convert.py sidecar json.
# env: CODE, LIST (lines: srx assay layout read_length d)
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1 || true
PY=/scratch/mforooz/epi4d_build/fraglen/venv/bin/python
W=/scratch/mforooz/epi4d_build/converter; REF=/scratch/mforooz/epi4d_build/ref
read -r SRX ASSAY LAYOUT RL D < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST")
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 NUMBA_CACHE_DIR=${SLURM_TMPDIR:-/tmp}/numba_cp1b
mkdir -p $W/cp1b
echo "start $(date -u +%FT%TZ) $(hostname) $SRX"
$PY $CODE/tools/epi4d_build/convert.py $W/calib/$SRX.bw $W/cp1b/$SRX.npz --assay $ASSAY --layout $LAYOUT \
    --read-length $RL --d $D --mask-dir $REF/masks --extra-meta "{\"srx\": \"$SRX\", \"cluster\": \"nibi\"}"
$PY $CODE/tools/epi4d_build/array_hashes.py $W/cp1b/$SRX.hashes.tsv $W/cp1b/$SRX.npz
echo "end $(date -u +%FT%TZ)"
