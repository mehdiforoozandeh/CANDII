#!/bin/bash
# Full-scale conversion + QC (F3, F4), run ON the cluster: storage check, job list of the next batch, one array.
#   full_submit.sh fir|nibi CODE_DIR BATCH [throttle] [max tracks] [extra sbatch args, e.g. --dependency=...]
# Fir converts its own mirror; Nibi converts the Solar mirror copied to from_solar/mirror_bw (PI, 2026-12-20).
# Storage stop rules: Fir /scratch no new write below 1.5 TB free or above 990K files; Nibi /scratch none above 18 TB.
# Nibi has no d table refresh: copy Fir's d_table.tsv and the build list to $W/.. before each Nibi batch.
set -euo pipefail
CL=$1; CODE=$2; BATCH=$3; TH=${4:-150}; MAX=${5:-0}; shift $(( $# < 5 ? $# : 5 ))
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1 || true
R=/scratch/mforooz/epi4d_build; export REF=$R/ref CODE E4_CLUSTER=$CL W=$R/converter/full
if [ "$CL" = fir ]; then
  export PY=/scratch/mforooz/epi4d_caonly/venv/bin/python MIRROR=$R/mirror/bw
  BL=$R/converter/lists/build_list_chipatlas_e2800add.tsv; DT=$R/fraglen/d_table.tsv; DONE=$R/converter/pilot/out
else
  export PY=$R/fraglen/venv/bin/python MIRROR=$R/from_solar/mirror_bw
  BL=$R/converter/lists/build_list_chipatlas_e2800add.tsv; DT=$R/converter/d_table.tsv; DONE=""
fi
read -r USED_T FILES_K < <(diskusage_report 2>/dev/null | grep '/scratch (user' | sed -E 's/.*\) *(-> *)?([0-9.]+)[TG]iB.* ([0-9]+)K\/[0-9]+K.*/\2 \3/')
echo "$CL scratch used ${USED_T} (TiB on Fir, GiB on Nibi), files ${FILES_K}K"
if [ "$CL" = fir ]; then OK='(19-u)>=1.5 && f<990'; else OK='u<18000 && f<990'; fi
awk -v u="$USED_T" -v f="$FILES_K" "BEGIN{exit !($OK)}" || { echo "STORAGE STOP"; exit 3; }
mkdir -p $W/logs $W/out
$PY $CODE/tools/epi4d_build/full_prep.py $BL $DT $MIRROR $CL $W $BATCH --max $MAX --done-dirs "$DONE"
L=$W/lists/$BATCH.txt; [ -s $L ] || { echo "nothing to convert"; exit 0; }
N=$(wc -l < $L)
LIST=$L sbatch --parsable --account=def-maxwl --gres=none --array=0-$((N-1))%$TH --export=ALL "$@" \
  --output=$W/logs/${BATCH}_%A_%a.out $CODE/slurm/epi4d_build/full_convert.sbatch
