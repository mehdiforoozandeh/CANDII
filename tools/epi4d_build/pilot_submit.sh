#!/bin/bash
# Submit the pilot conversion array on one cluster (run ON that cluster, after pilot_prep.py wrote the job lists).
#   pilot_submit.sh fir|solar CODE_DIR [throttle]
# Fir: def-maxwl, 5 CPUs / 20 GB (convert 10.0 GB, QC 13.5 GB peak measured). Solar: compbio-lab-long; the
# preemptible cs-gpu-research partition is used with --requeue when SOLAR_PART=cs-gpu-research.
set -euo pipefail
CL=$1; CODE=$2; TH=${3:-45}
if [ "$CL" = fir ]; then
  export PY=/scratch/mforooz/epi4d_caonly/venv/bin/python W=/scratch/mforooz/epi4d_build/converter
  export REF=/scratch/mforooz/epi4d_build/ref MIRROR=/scratch/mforooz/epi4d_build/mirror/bw
  module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1 || true
  EXTRA="--account=def-maxwl --gres=none"
else
  export PY=/project/compbio-lab/mfa76/envs/epi4d_conv/bin/python W=/project/compbio-lab/mfa76/epi4d_build/converter
  export REF=/project/compbio-lab/mfa76/epi4d_build/ref MIRROR=/project/compbio-lab/mfa76/epi4d_build/mirror/bw
  EXTRA="-A compbio-lab -p ${SOLAR_PART:-compbio-lab-long}"
fi
export CODE LIST=${LIST_OVERRIDE:-$W/pilot/pilot_jobs_$CL.txt} E4_CLUSTER=$CL
N=$(wc -l < $LIST)
mkdir -p $W/logs $W/pilot/out
sbatch --parsable $EXTRA --array=0-$((N-1))%$TH --export=ALL --output=$W/logs/pilot_%A_%a.out \
  $CODE/slurm/epi4d_build/pilot_convert.sbatch
