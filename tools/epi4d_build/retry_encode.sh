#!/bin/bash
# Step E retry: resubmit every unit whose last run failed (status/units/<unit>.fail) on one cluster,
# with the newest kit on that cluster. A unit that is running has no marker (the worker deletes it at
# start), so a unit is never submitted twice.   tools/epi4d_build/retry_encode.sh fir|nibi|solar [throttle]
set -euo pipefail
CL=${1:?fir|nibi|solar}; T=${2:-10}
case $CL in
  fir)   R=/scratch/mforooz/epi4d_build/encode; SB="--account=def-maxwl --mem-per-cpu=3900M"; EXP="" ;;
  nibi)  R=/scratch/mforooz/epi4d_build/encode; SB="--account def-maxwl --mem=48G"; EXP="" ;;
  solar) R=/project/compbio-lab/mfa76/epi4d_build/encode
         SB="-A compbio-lab -p cs-gpu-research --requeue --mem=48G --exclude=cs-gpu1,cs-gpu3,cs-venus-18,cs-venus-20,cs-venus-15,cs-venus-13,cs-venus-16 --export=ALL"
         EXP="export EPI4D_ENV_TAR=$R/env/miniforge.tar EPI4D_ENV_ROOT=/localscratch/mfa76/epi4d_pilot/env EPI4D_SIF_SRC=$R/images/chip-seq-pipeline_v2.2.2.sif;" ;;
esac
ssh -o BatchMode=yes "$CL" "set -e; cd $R; K=\$(ls -td $R/code/*/ | head -1); K=\${K%/}
  L=retry_\$(date -u +%Y%m%dT%H%M).txt; ls status/units | grep '\.fail\$' | sed 's/\.fail\$//' > \$L
  N=\$(wc -l < \$L); [ \$N -gt 0 ] || { echo 'no failed units'; exit 0; }
  $EXP sbatch $SB --array=0-\$((N-1))%$T -c 12 -t 1-00:00:00 -J epi4d_enc_retry -o logs/slurm/%x_%A_%a.out \
    \$K/slurm/epi4d_build/encode_job.sh \$K \$K/configs/epi4d_build/encode_$CL.json $R/\$L 3
  echo \"\$N units from \$L\""
