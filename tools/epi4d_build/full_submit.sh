#!/bin/bash
# Full-scale conversion + QC (F3, F4), run ON the cluster: storage check, job list of the next batch, one array.
#   full_submit.sh fir|nibi CODE_DIR BATCH [throttle] [max tracks] [extra sbatch args, e.g. --dependency=...]
# Fir converts its own mirror; Nibi converts the Solar mirror copied to from_solar/mirror_bw (PI, 2026-12-20).
# Storage stop rules: Fir /scratch no new write below 1.5 TB free or above 990K files; Nibi /scratch no new
# submission above 17.5 TB (15.9 TiB; PI quota 20 TB).
# Nibi reads its own merged d table (fraglen/tables/d_table.tsv: Nibi streams plus Fir results), and converts a copied
# bigWig only when its size equals the source size in converter/want_sizes.tsv.
set -euo pipefail
# PREP_ARGS (env): extra full_prep.py flags, e.g. --route-c after the time box, --dry to count only.
CL=$1; CODE=$2; BATCH=$3; TH=${4:-150}; MAX=${5:-0}; shift $(( $# < 5 ? $# : 5 ))
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1 || true
R=/scratch/mforooz/epi4d_build; export REF=$R/ref CODE E4_CLUSTER=$CL W=$R/converter/full
if [ "$CL" = fir ]; then
  export PY=/scratch/mforooz/epi4d_caonly/venv/bin/python MIRROR=$R/mirror/bw; NICE=""
  BL=$R/converter/lists/build_list_chipatlas_e2800add.tsv; DT=$R/fraglen/d_table.tsv; DONE=$R/converter/pilot/out
else
  export PY=$R/fraglen/venv/bin/python MIRROR=$R/from_solar/mirror_bw
  NICE=--nice=1000   # the stream alignment pool and FASTQ counting keep priority on Nibi cores
  BL=$R/converter/lists/build_list_chipatlas_e2800add.tsv; DT=$R/fraglen/tables/d_table.tsv; DONE=""
  WANT=$R/converter/want_sizes.tsv    # source sizes (Solar mirror ledgers, then ChIP-Atlas HEAD by want_fill.sh)
fi
read -r USED_T FILES_K < <(diskusage_report 2>/dev/null | grep '/scratch (user' | sed -E 's/.*\) *(-> *)?([0-9.]+)([TG])iB.* ([0-9]+)K\/[0-9]+K.*/\2 \3 \4/' | awk '{print ($2=="G" ? $1/1024 : $1), $3}')
echo "$CL scratch used ${USED_T} TiB, files ${FILES_K}K"
if [ "$CL" = fir ]; then OK='(19-u)>=1.5 && f<990'; else OK="u<${NIBI_MAX_TIB:-15.9} && f<990"; fi
awk -v u="$USED_T" -v f="$FILES_K" "BEGIN{exit !($OK)}" || { echo "STORAGE STOP"; exit 3; }
mkdir -p $W/logs $W/out
$PY $CODE/tools/epi4d_build/full_prep.py $BL $DT $MIRROR $CL $W $BATCH --max $MAX --done-dirs "$DONE" ${WANT:+--want $WANT} ${PREP_ARGS:-}
case " ${PREP_ARGS:-} " in *" --dry "*) exit 0;; esac
L=$W/lists/$BATCH.txt; [ -s $L ] || { echo "nothing to convert"; exit 0; }
N=$(wc -l < $L)
LIST=$L sbatch --parsable --account=def-maxwl --gres=none --array=0-$((N-1))%$TH --export=ALL $NICE "$@" \
  --output=$W/logs/${BATCH}_%A_%a.out $CODE/slurm/epi4d_build/full_convert.sbatch
