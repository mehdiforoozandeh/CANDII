#!/bin/bash
#SBATCH --job-name=epi4d_pilot_conv
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=1:30:00
#SBATCH --requeue
# Pilot step P (BUILD_PLAN.md section 9): one pilot track per array task: the bigWig (mirror copy, else fetched),
# convert.py, qc.py score. Cluster settings come from the environment (pilot_submit.sh sets them):
#   PY, CODE, W (route folder), REF (ref folder with masks/ and qc/), MIRROR (mirror bw folder), LIST
# Fir adds --account=def-maxwl --gres=none; Solar adds -A compbio-lab -p compbio-lab-long (or cs-gpu-research).
exec 2>&1
set -euo pipefail
read -r SRX ASSAY LAYOUT RL D ROUTE < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST")
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1 NUMBA_CACHE_DIR=$W/tmp/numba_${SLURM_ARRAY_TASK_ID}
O=$W/pilot/out; BWD=$W/pilot/bw; mkdir -p $O $BWD
echo "start $(date -u +%FT%TZ) $(hostname) $SRX $ASSAY $LAYOUT L0=$RL d=$D route=$ROUTE"
BW=$MIRROR/$SRX.bw
if [ ! -s "$BW" ]; then
  BW=$BWD/$SRX.bw; U=https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/$SRX.bw
  UA="epi4d-build/1.0 (academic research mirror; ChIP-Atlas hg38 bigWig)"
  t0=$(date +%s)
  if [ ! -s "$BW" ]; then
    want=$(curl -sSIL -A "$UA" --max-time 60 "$U" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v}')
    curl -sSfL -A "$UA" --retry 3 --max-time 3600 -C - -o "$BW.part" "$U"
    [ "$(stat -c %s $BW.part)" = "$want" ] && mv $BW.part $BW
  fi
  echo "fetched $SRX in $(( $(date +%s)-t0 )) s, $(stat -c %s $BW) bytes"
fi
[ -s $O/$SRX.json ] || /usr/bin/time -v $PY $CODE/tools/epi4d_build/convert.py $BW $O/$SRX.npz --assay $ASSAY \
    --layout $LAYOUT --read-length $RL --d $D --mask-dir $REF/masks \
    --extra-meta "{\"srx\": \"$SRX\", \"d_route\": \"$ROUTE\", \"cluster\": \"${E4_CLUSTER:-}\"}" 2> $O/$SRX.convert.time
L=$($PY -c "import json,sys;print(json.load(open(sys.argv[1]))['L'])" $O/$SRX.json)
[ -s $O/$SRX.qc.json ] || /usr/bin/time -v $PY $CODE/tools/epi4d_build/qc.py score $O/$SRX.npz --L $L --assay $ASSAY \
    --ref-dir $REF/qc --mask-dir $REF/masks --out $O/$SRX.qc.json 2> $O/$SRX.qc.time
grep -h -E "Maximum resident|Elapsed" $O/$SRX.convert.time $O/$SRX.qc.time || true
echo "end $(date -u +%FT%TZ)"
