#!/bin/bash
#SBATCH --job-name=epi4d_full_conv
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=1:00:00
#SBATCH --requeue
# Step F3 + F4 at full scale: one route-F track per array task: convert.py (frozen recipe) then qc.py score.
# Reads the bigWig from the local mirror only (ruling 43: no network); a missing bigWig is logged "no_bw" and skipped.
# Env: PY, CODE, W (work folder: out/ and lists/), REF (masks/, qc/), MIRROR, LIST, E4_CLUSTER.
# Memory: convert 10.0 GB, QC 13.5 GB peak (pilot) -> 16 GB = 4 cores at Fir's 4000 MB per core.
exec 2>&1
set -euo pipefail
read -r SRX ASSAY LAYOUT RL D ROUTE < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST")
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 NUMBA_CACHE_DIR=${TMPDIR:-/tmp}/numba_$SLURM_JOB_ID
O=$W/out; mkdir -p $O
TV=""; [ -x /usr/bin/time ] && TV="/usr/bin/time -v"   # Nibi compute nodes have no /usr/bin/time
echo "start $(date -u +%FT%TZ) $(hostname) $SRX $ASSAY $LAYOUT L0=$RL d=$D route=$ROUTE"
BW=$MIRROR/$SRX.bw
[ -s "$BW" ] || { echo "no_bw $SRX"; exit 0; }
[ -s $O/$SRX.json ] || $TV $PY $CODE/tools/epi4d_build/convert.py $BW $O/$SRX.npz --assay $ASSAY \
    --layout $LAYOUT --read-length $RL --d $D --mask-dir $REF/masks \
    --extra-meta "{\"srx\": \"$SRX\", \"d_route\": \"$ROUTE\", \"cluster\": \"${E4_CLUSTER:-}\"}"
L=$($PY -c "import json,sys;print(json.load(open(sys.argv[1]))['L'])" $O/$SRX.json)
[ -s $O/$SRX.qc.json ] || $TV $PY $CODE/tools/epi4d_build/qc.py score $O/$SRX.npz --L $L --assay $ASSAY \
    --ref-dir $REF/qc --mask-dir $REF/masks --out $O/$SRX.qc.json
echo "end $(date -u +%FT%TZ)"
