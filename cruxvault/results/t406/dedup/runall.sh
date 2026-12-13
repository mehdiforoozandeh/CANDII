#!/bin/bash
# t406 C1: dedup-off pre-test on the sparse validation targets that hold a pooled nodedup view.
# Rebuilds this folder:   bash runall.sh     (no arguments; Fir only; never resubmits)
# Tool: tools/t406/dedup_pretest.py; job body: slurm/t406/submit_dedup.sh. Decodes: `on` (the
# fair C', dedup_on 1) and `off` (the same C', dedup_on 0); mu only; chr1, chr8, chr21.
# `on` is read from the stored fair prediction ($FP, array 9296980, the same decode with the same
# kit, run, tables and C'); the smoke checks that claim. Steps, by JOBS.txt:
#   1. no `smoke` line: copy tools/t406 to $O/code (frozen from here on), write $O/units.tsv, then
#      the smoke: C09M20, arms on,off re-predicted on chr21 with 4 CPUs (also the cost probe), and
#      its metrics (afterok) with the re-predicted `on` checked against the stored file.
#   2. no `predict` line: the smoke is COMPLETED and passes three gates: (a) the echo shows dedup_on
#      fed 1 in `on` and 0 in `off`, and no other column differs; (b) the re-predicted `on` matches
#      the stored fair counts (r >= 0.999); (c) the projected cost <= BUDGET. Then the `off` array.
#   3. no `metrics` line: the off array is done and the stored array is not live. Units with no
#      stored `on` get an `on` array (`predict_on`); then the metrics array (afterany).
#   4. pull: the metrics parts, `collect` writes dedup_per_target.tsv and dedup_summary.tsv here,
#      the measured cost (sacct, CPU-h) goes to JOBS.txt. Last line: `PULLED <n> files`.
# Outputs on Fir: /scratch/mforooz/t406/C1/{pred,metrics,smoke,logs}. ssh exit 69/255: `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
O=/scratch/mforooz/t406/C1
FP=/scratch/mforooz/t406/FP/pred
FPJOB=9296980
KIT=/project/def-maxwl/mforooz/onion_kit/T399
RUN=/project/def-maxwl/mforooz/ONION/runs_t401/rcp_combo_w2x_unet_ext/seed0
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EV=/scratch/mforooz/t406/sparse/evalset_sparse.json
U=$O/units.tsv
SMOKE_TRACK=C09M20; BUDGET=80
EXCL=--exclude=fc10713,fc10715,fc30238
PARGS="--run $RUN --tables $TABLES --stats-tables $TABLES --evalset $EV --units $U"

remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
states() { { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-01 -j $1 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*) return 0 ;; esac; return 1; }
sb() { remote "cd $O && sbatch --parsable $*" | cut -d';' -f1; }
ndone() { remote "ls $O/$1 2>/dev/null | grep -c '\.json$'" || true; }

# 1. smoke
if [ -z "$(jobline smoke)" ]; then
  remote "mkdir -p $O/code/tools/t406 $O/logs"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$O/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/submit_dedup.sh" "$H:$O/submit_dedup.sh"
  rsync -a -e 'ssh -o BatchMode=yes' ../sparse/tracks_sparse.tsv "$H:$O/tracks_sparse.tsv"
  remote "cd $O/code && python3 tools/t406/dedup_pretest.py units --index $O/tracks_sparse.tsv --tables $TABLES --out $U" >&2 || true
  ST=$(remote "awk -F'\t' -v t=$SMOKE_TRACK '\$2==t{print \$1}' $U")
  [ -n "$ST" ] || { echo "smoke track $SMOKE_TRACK not in $U" >&2; exit 1; }
  J=$(sb "--job-name=t406_c1_smoke --time=1:00:00 --cpus-per-task=4 --mem=16000M $EXCL --array=$ST \
      --output=$O/logs/%x_%A_%a.out $O/submit_dedup.sh predict $O/code $KIT $PARGS --out $O/smoke --arms on,off --chroms chr21")
  M=$(sb "--job-name=t406_c1_smoke_m --time=0:40:00 --cpus-per-task=2 --mem=16000M $EXCL --array=$ST \
      --dependency=afterok:$J --output=$O/logs/%x_%A_%a.out $O/submit_dedup.sh metrics $O/code $KIT \
      --units $U --pred $O/smoke --out $O/smoke --check-on $FP/counts --chroms chr21")
  printf 'n_units\t%s\nsmoke\t%s\nsmoke_metrics\t%s\n' "$(remote "awk 'END{print NR-1}' $U")" "$J" "$M" >> JOBS.txt
  echo "PENDING $J $M"; exit 0
fi
N=$(jobline n_units)

# 2. gates, then the off array
if [ -z "$(jobline predict)" ]; then
  J=$(jobline smoke); M=$(jobline smoke_metrics); s="$(states "$J,$M")"
  if live "$s"; then echo "PENDING $J $M"; exit 0; fi
  [ "$(echo "$s" | tr ' ' '\n' | grep -c COMPLETED)" = 2 ] || { echo "smoke failed: $s (logs $O/logs)" >&2; exit 1; }
  ECHO=$(remote "cat $O/smoke/echo/$SMOKE_TRACK.tsv"); echo "$ECHO" >&2
  echo "$ECHO" | awk -F'\t' 'NR>1{ if($3=="dedup_on"){ if(!($5==1 && $6==0)) bad=1 } else if($5!=$6) bad=1 } END{exit bad}' \
    || { echo "gate (a) failed: the arms differ elsewhere than dedup_on, or dedup_on is not 1 / 0" >&2; exit 1; }
  R=$(remote "python3 -c \"import json;print(json.load(open('$O/smoke/parts/$SMOKE_TRACK.json'))['on_repro_r'])\"")
  awk -v r="$R" 'BEGIN{exit !(r >= 0.999)}' || { echo "gate (b) failed: on re-predicted vs stored r $R" >&2; exit 1; }
  ST=$(remote "awk -F'\t' -v t=$SMOKE_TRACK '\$2==t{print \$1}' $U")
  SEC=$(remote "grep -o 'chr21: [0-9]* bins, 2 arms in [0-9.]* s' $O/logs/t406_c1_smoke_${J}_$ST.out" | awk '{print $7}')
  MS=$(remote "sacct -S 2026-12-01 -j $M -X -n -o ElapsedRaw" | awk '{s+=$1} END{print s}')
  SC=$(remote "sacct -S 2026-12-01 -j $J,$M -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.2f", s/3600}')
  # chr21 is 1,868,399 of the 17,632,200 bins of chr1+chr8+chr21 (x 9.437); off is 1 of the 2
  # smoke arms; + 300 s venv setup; 4 CPUs. metrics: smoke elapsed x 9.437 (upper bound), 2 CPUs.
  read -r PT PROJ <<< "$(awk -v s="$SEC" -v m="$MS" -v n="$N" -v sc="$SC" 'BEGIN{t=s/2*9.437+300;
    printf "%d %.1f", t, sc + n*(t*4 + m*9.437*2)/3600}')"
  echo "smoke chr21 2 arms 4 CPUs ${SEC} s; metrics ${MS} s; projected ${PROJ} CPU-h incl. smoke (budget $BUDGET)" >&2
  awk -v p="$PROJ" -v b=$BUDGET 'BEGIN{exit !(p <= b)}' || { echo "gate (c) failed: $PROJ CPU-h > $BUDGET" >&2; exit 1; }
  TL=$(( (PT * 5 / 2) / 60 + 15 ))
  A=$(sb "--job-name=t406_c1_off --time=$TL --cpus-per-task=4 --mem=16000M $EXCL --array=0-$((N - 1))%12 \
      --output=$O/logs/%x_%A_%a.out $O/submit_dedup.sh predict $O/code $KIT $PARGS --out $O/pred --arms off")
  printf 'projection_cpu_h\t%s\npredict_time_min\t%s\npredict\t%s\n' "$PROJ" "$TL" "$A" >> JOBS.txt
  echo "PENDING $A"; exit 0
fi

# 3. on for units with no stored decode, then the metrics array
A=$(jobline predict)
if [ -z "$(jobline metrics)" ]; then
  s="$(states "$A")"
  if live "$s"; then echo "PENDING $A (off done $(ndone pred/done)/$N)"; exit 0; fi
  [ "$(ndone pred/done)" = "$N" ] || { echo "off array ended with $(ndone pred/done) of $N done: $s (logs $O/logs)" >&2; exit 1; }
  MISS=$(remote "awk -F'\t' 'NR>1{print \$1, \$2}' $U | while read -r i t; do [ -f $FP/done/\$t.json ] || echo \$i; done" | paste -sd, -)
  if [ -n "$MISS" ] && live "$(states $FPJOB)"; then echo "PENDING $FPJOB (stored on decode, missing tasks $MISS)"; exit 0; fi
  DEP=""
  if [ -n "$MISS" ]; then
    P=$(jobline predict_on)
    if [ -z "$P" ]; then
      TL=$(jobline predict_time_min)
      P=$(sb "--job-name=t406_c1_on --time=$TL --cpus-per-task=4 --mem=16000M $EXCL --array=$MISS%12 \
          --output=$O/logs/%x_%A_%a.out $O/submit_dedup.sh predict $O/code $KIT $PARGS --out $O/pred --arms on")
      printf 'predict_on\t%s\n' "$P" >> JOBS.txt
    fi
    DEP="--dependency=afterany:$P"
  fi
  B=$(sb "--job-name=t406_c1_met --time=1:00:00 --cpus-per-task=2 --mem=24000M $EXCL --array=0-$((N - 1))%12 \
      $DEP --output=$O/logs/%x_%A_%a.out $O/submit_dedup.sh metrics $O/code $KIT \
      --units $U --pred $O/pred --out $O/metrics --on-fp $FP")
  printf 'metrics\t%s\n' "$B" >> JOBS.txt
  echo "PENDING $B"; exit 0
fi

# 4. pull
B=$(jobline metrics); P=$(jobline predict_on)
n=$(ndone metrics/parts)
if [ "${n:-0}" -lt "$N" ] && live "$(states "$B${P:+,$P}")"; then echo "PENDING $B (parts $n/$N)"; exit 0; fi
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
rsync -a -e 'ssh -o BatchMode=yes' "$H:$O/metrics/parts/" "$TMP/parts/"
IDS="$(jobline smoke),$(jobline smoke_metrics),$A,$B${P:+,$P}"
COST=$(remote "sacct -S 2026-12-01 -j $IDS -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
grep -q '^cost_cpu_h' JOBS.txt || printf 'cost_cpu_h\t%s\n' "$COST" >> JOBS.txt
PYTHONPATH="$REPO/src:$REPO" "$PY" "$REPO/tools/t406/dedup_pretest.py" collect --parts "$TMP/parts" --out . --expected "$N" >&2 || true
echo "measured cost $COST CPU-h (sacct ElapsedRaw x AllocCPUS)" >&2
echo "PULLED $(ls "$TMP/parts" | wc -l | tr -d ' ') files"
