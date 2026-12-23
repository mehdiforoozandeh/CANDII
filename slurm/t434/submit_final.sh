#!/bin/bash
# t434 FINAL (D270): train recipe v2's models on the complete EIC dataset eic_v1_7_acc34of34, on Fir.
# Copied from submit_base.sh (C7); only the data paths, run names, job names and kit change.
# The blind Average is not built here: blind boards wait for the PI's registration (D262).
# Original C7 header follows.
# t434 C7: train the base model on Fir. Max's formula head (tools/minicandi/mm_head.py) on our U-Net
# with extended counts (tables eic_v1_3), undeduplicated DNase-seq core (config key
# nodedup_base_view; tools/t434/nd_views.py). 3 train-only seeds and 3 train+val seeds.
# Run from the repo root on the Mac; called by cruxvault/results/t434/base/runall.sh:
#
#   bash slurm/t434/submit_base.sh            (DRY_RUN=1 prints the sbatch lines, submits nothing)
#
# Chain (each job name is submitted once; a name already in JOBS.tsv is never resubmitted):
#   t434_final_avg_to, t434_final_avg_tv, t434_final_avg_blind   Average builds (tools/t406/
#       final_average.py build, digest, role check over every group)
#   t434_final_smoke     afterok both training Averages: tools/t434/nd_views.py smoke (runs
#       tools/t406/final_smoke.py on both configs, then the view-rule checks)
#   t434_final_to_s{0,1,2}, t434_final_tv_s{0,1,2}   afterok the smoke
# A dependency is chained only while it is live (pending or running); a COMPLETED one is not
# chained; any other state stops the script. Every sbatch first passes
# `python -m tools.t434.budget gate --add <cap>`, and its row goes to R/base/JOBS.tsv.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
KIT=/scratch/mforooz/t434/final/kit_T434F2   # copy of T434AUDITFIX + the smoke fix (final_smoke.py, nd_views.py); /project is at its file limit
O=/project/def-maxwl/mforooz/ONION
T13=/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34   # complete EIC dataset, D270
RUNS=/scratch/mforooz/t434/final/runs   # not /project: its group file limit is full (4,999K of 5,000K)
TT=$RUNS/mm_tracks_eic_v1_7_acc34of34_nd.tsv
TT408=$O/runs_t408/mm_tracks_eic_v1_3.tsv
BASE_RUN=$O/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0
AUX=/scratch/mforooz/t434/aux
AVG_TO=$AUX/eic_v1_7_acc34of34_nd_average.h5
AVG_TV=$AUX/eic_v1_7_acc34of34_nd_trainval_average.h5
AVG_BL=$AUX/eic_v1_7_acc34of34_nd_trainval_blind_average.h5
CFG_TO=/scratch/mforooz/t434/final/configs/final_mm_nd_trainonly.json   # repo copy: tools/minicandi/configs/t434/
CFG_TV=/scratch/mforooz/t434/final/configs/final_mm_nd_trainval.json
LOGS=$RUNS/final_logs
# The blind Average drops the 11 ids that the blind tables (Nibi) do not count as training base
# views under the train+val config (t406 role check 30092136; cruxvault/results/t406/final/
# BLIND.md). None of them is a converted DNase-seq unit, so the rule does not change this list.
DROP=ENCSR000ENI.pooled.uniform.se,ENCSR000EQB.pooled.uniform.se,ENCSR000FEK.pooled.uniform.se,ENCSR083STA.pooled.uniform.se,ENCSR184LMY.pooled.uniform.se,ENCSR237WJY.pooled.uniform.se,ENCSR489NAM.pooled.uniform.se,ENCSR620QNS.pooled.uniform.se,ENCSR620WAR.pooled.uniform.se,ENCSR731QLJ.pooled.uniform.se,ENCSR521AIV.br1.uniform.base
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
COMMON="--account=def-maxwl --parsable --exclude=$EXCL --nice=100 --gres=none --export=ALL"
JOBS=$REPO/cruxvault/results/t434/final/JOBS.tsv
PY=(env PYTHONPATH="$REPO/src" /Users/mforooz/miniforge3/envs/candii/bin/python)
DRY=${DRY_RUN:-0}
SFX=${NAME_SUFFIX:-}   # _r1: retry after the smoke 12307206 failed on two eic_v1_3 expectations
T17SHA=00b1d61e53d75f2a874d32907cffdfdcc5cdf0aa5e318157d265b10d2a4f7f60   # tables_sha256 of eic_v1_7_acc34of34

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
recorded() { [ -f "$JOBS" ] && awk -F'\t' -v n="$1" '$1==n{print $3}' "$JOBS" | tail -1; }

dep() {  # dep <name>...: prints "--dependency=afterok:a:b --kill-on-invalid-dep=yes" or ""
  local ids=() n id st
  for n in "$@"; do
    id=$(recorded "$n")
    if [ -z "$id" ]; then
      [ "$DRY" = 1 ] && { ids+=("DRY_$n"); continue; }
      echo "dependency $n is not recorded" >&2; exit 2
    fi
    st=$(remote "sacct -j $id -X -n -o State" | awk 'NF==1 && $1 ~ /^[A-Z_]+$/{print $1; exit}')
    case "$st" in
      COMPLETED) ;;
      ""|PENDING|RUNNING|CONFIGURING|REQUEUED|RESIZING|SUSPENDED) ids+=("$id") ;;
      *) echo "dependency $n ($id) is $st: not chaining; fix it and record a retry" >&2; exit 2 ;;
    esac
  done
  [ ${#ids[@]} -eq 0 ] || echo "--dependency=afterok:$(IFS=:; echo "${ids[*]}") --kill-on-invalid-dep=yes"
}

submit() {  # submit <name> <cpus> <time> <mem> <cap> <dep args> <output> <command...>
  local name=$1 cpus=$2 time=$3 mem=$4 cap=$5 deps=$6 out=$7; shift 7
  if [ -n "$(recorded "$name")" ]; then echo "$name: recorded $(recorded "$name"), skip"; return; fi
  local line="sbatch $COMMON --job-name=$name --cpus-per-task=$cpus --time=$time --mem=$mem $deps --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY $line"; return; fi
  (cd "$REPO" && "${PY[@]}" -m tools.t434.budget gate --add "$cap") || { echo "budget gate refused $name" >&2; exit 1; }
  local id
  id=$(remote "cd $RUNS && $line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || { echo "$name: sbatch gave '$id'" >&2; exit 1; }
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\tfir\t%s\t\t%s\t%s\t%s\t%s\n' "$name" "$id" "$cpus" "$time" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id"
}

remote "test -d $KIT/tools/t434 && test -e $CFG_TO && test -e $CFG_TV && test -e $BASE_RUN/run.json && test -e $T13/measurements.tsv" \
  || { echo "kit $KIT, its configs, $BASE_RUN/run.json or $T13 missing (push the kit first)" >&2; exit 2; }
if [ "$DRY" != 1 ]; then
  remote "mkdir -p $LOGS $AUX $RUNS/final_smoke $RUNS/final_mm_nd_trainonly/seed{0,1,2} $RUNS/final_mm_nd_trainval/seed{0,1,2}"
  # mm side table: tools/minicandi/mm_track_table.py over eic_v1_3 (login node; stdlib only).
  # The view rule leaves the tables unchanged, so it is expected to equal the t408 table.
  remote "test -s $TT || python3 $KIT/tools/minicandi/mm_track_table.py $T13 $TT"
fi

AVJ="$KIT/slurm/t406/final_job.sh avgtool $KIT $KIT"
submit t434_final_avg_to 3 3:00:00 12000M 9 "" "$LOGS/%x_%j.out" \
  "$AVJ 'build --tables $T13 --config $CFG_TO --out $AVG_TO' 'digest --average $AVG_TO --out $AVG_TO.digest.json' 'check --tables $T13 --config $CFG_TO --mode train --average $AVG_TO --out $AUX/rolecheck_v17_nd_average.tsv'"
submit t434_final_avg_tv 3 3:00:00 12000M 9 "" "$LOGS/%x_%j.out" \
  "$AVJ 'build --tables $T13 --config $CFG_TV --out $AVG_TV' 'digest --average $AVG_TV --out $AVG_TV.digest.json' 'check --tables $T13 --config $CFG_TV --mode train --average $AVG_TV --out $AUX/rolecheck_v17_nd_trainval_average.tsv'"
# (blind Average deferred; see header)
submit t434_final_smoke$SFX 2 1:00:00 8000M 2 "$(dep t434_final_avg_to t434_final_avg_tv)" "$LOGS/%x_%j.out" \
  "$KIT/slurm/onion_kit/run.sh $KIT tools/t434/nd_views.py smoke --kit $KIT --tables $T13 --to-config $CFG_TO --tv-config $CFG_TV --base-run $BASE_RUN --track-table $TT --out $RUNS/final_smoke$SFX --want-to 31 --want-tv 34 --expect-tables-sha256 $T17SHA"
SM=$(dep t434_final_smoke$SFX)
for s in 0 1 2; do
  OUT=$RUNS/final_mm_nd_trainonly/seed$s
  submit t434_final_to_s$s$SFX 12 16:00:00 48000M 88 "$SM" "$OUT/train_%j.out" \
    "$KIT/slurm/minicandi/train.sh $KIT $CFG_TO $T13 $s $OUT cpu"
done
for s in 0 1 2; do
  OUT=$RUNS/final_mm_nd_trainval/seed$s
  submit t434_final_tv_s$s$SFX 12 16:00:00 48000M 88 "$SM" "$OUT/train_%j.out" \
    "$KIT/slurm/minicandi/train.sh $KIT $CFG_TV $T13 $s $OUT cpu"
done
