#!/bin/bash
# Full-scale conversion + QC on Fir (run ON Fir): storage check, job list of the next batch, one array.
#   full_submit.sh CODE_DIR BATCH [throttle] [max tracks] [extra sbatch args, e.g. --dependency=...]
# Storage stop rule (BUILD_PLAN section 5, common brief): no new write below 1.5 TB free or above 990K files on /scratch.
set -euo pipefail
CODE=$1; BATCH=$2; TH=${3:-150}; MAX=${4:-0}; shift $(( $# < 4 ? $# : 4 ))
export PY=/scratch/mforooz/epi4d_caonly/venv/bin/python W=/scratch/mforooz/epi4d_build/converter/full
export REF=/scratch/mforooz/epi4d_build/ref MIRROR=/scratch/mforooz/epi4d_build/mirror/bw CODE E4_CLUSTER=fir
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1 || true
read -r USED_T FILES_K < <(diskusage_report 2>/dev/null | awk '/\/scratch \(user/{u=$4;gsub(/TiB\/?/,"",u);split($6,f,"/");gsub("K","",f[1]);print u,f[1]}')
echo "scratch used ${USED_T} TiB of 19, files ${FILES_K}K"
awk -v u="$USED_T" -v f="$FILES_K" 'BEGIN{exit !((19-u)>=1.5 && f<990)}' || { echo "STORAGE STOP"; exit 3; }
mkdir -p $W/logs $W/out
$PY $CODE/tools/epi4d_build/full_prep.py /scratch/mforooz/epi4d_build/converter/lists/build_list_chipatlas_e2800add.tsv \
  /scratch/mforooz/epi4d_build/fraglen/d_table.tsv $MIRROR fir $W $BATCH --max $MAX \
  --done-dirs /scratch/mforooz/epi4d_build/converter/pilot/out
L=$W/lists/$BATCH.txt; [ -s $L ] || { echo "nothing to convert"; exit 0; }
N=$(wc -l < $L)
LIST=$L sbatch --parsable --account=def-maxwl --gres=none --array=0-$((N-1))%$TH --export=ALL "$@" \
  --output=$W/logs/${BATCH}_%A_%a.out $CODE/slurm/epi4d_build/full_convert.sbatch
