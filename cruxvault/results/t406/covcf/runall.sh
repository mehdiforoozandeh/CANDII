#!/bin/bash
# t406 CF: target-covariate counterfactual on the 43 sparse validation targets (hypothesis h103).
# Rebuilds this folder:   bash runall.sh     (no arguments; Fir only; never resubmits)
# Tool: tools/t406/cf_predict.py; job body: slurm/t406/submit_cf.sh. Arms: A original (the S1
# prediction), B blind setup, C clamped; chromosomes chr1, chr8, chr21. Steps, by JOBS.txt:
#   1. no `smoke` line: copy tools/t406 to $O/code (frozen from here on), then the smoke: task 3
#      (C09M20, broad histone), arms A,B,C re-predicted on chr21, and its metrics (afterok).
#   2. no `predict` line: the smoke must be COMPLETED and pass three gates: (a) the covariate echo
#      shows arm B fed another read length and platform than A; (b) the re-predicted A matches the
#      S1 file (r >= 0.999); (c) the projected cost <= 250 CPU-h, from the `probe4` job (task 3,
#      arms B,C, chr21, 4 CPUs; the 8-CPU 3-arm smoke took 450 s on chr21, which projects over
#      budget). Then the predict array (0-42%12, arms B,C, 4 CPUs) and the metrics array
#      (afterany). Prints `PENDING <ids>`.
#   3. pull: the metrics parts to a temp folder, `cf_predict collect` writes cf_per_target.tsv and
#      cf_summary.tsv here, the measured cost (sacct, CPU-h) goes to JOBS.txt. Last line: verdict.
# Outputs on Fir: /scratch/mforooz/t406/CF/{pred,metrics,smoke,logs}. ssh exit 69/255: `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
O=/scratch/mforooz/t406/CF
KIT=/project/def-maxwl/mforooz/onion_kit/T399
RUN=/project/def-maxwl/mforooz/ONION/runs_t401/rcp_combo_w2x_unet_ext/seed0
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EV=/scratch/mforooz/t406/sparse/evalset_sparse.json
IDX=$O/tracks_sparse.tsv
N=43; SMOKE_TASK=3; BUDGET=250
EXCL=--exclude=fc10713,fc10715,fc30238
PARGS="--run $RUN --tables $TABLES --evalset $EV --index $IDX"

remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
# sacct on Fir lists nothing for a job that never started: squeue first, then sacct from a fixed start
states() { { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-01 -j $1 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*) return 0 ;; esac; return 1; }
sb() { remote "cd $O && sbatch --parsable $*" | cut -d';' -f1; }

# 1. smoke
if [ -z "$(jobline smoke)" ]; then
  remote "mkdir -p $O/code/tools/t406 $O/logs"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$O/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/submit_cf.sh" "$H:$O/submit_cf.sh"
  rsync -a -e 'ssh -o BatchMode=yes' ../sparse/tracks_sparse.tsv "$H:$IDX"
  J=$(sb "--job-name=t406_cf_smoke --time=1:00:00 --cpus-per-task=8 --mem=32000M $EXCL --array=$SMOKE_TASK \
      --output=$O/logs/%x_%A_%a.out $O/submit_cf.sh predict $O/code $KIT $PARGS --out $O/smoke --arms A,B,C --chroms chr21")
  M=$(sb "--job-name=t406_cf_smoke_m --time=0:40:00 --cpus-per-task=2 --mem=16000M $EXCL --array=$SMOKE_TASK \
      --dependency=afterok:$J --output=$O/logs/%x_%A_%a.out $O/submit_cf.sh metrics $O/code $KIT \
      --index $IDX --pred $O/smoke --out $O/smoke --chroms chr21")
  printf 'smoke\t%s\nsmoke_metrics\t%s\n' "$J" "$M" >> JOBS.txt
  echo "PENDING $J $M"; exit 0
fi

# 2. gates, then the arrays
if [ -z "$(jobline predict)" ]; then
  J=$(jobline smoke); M=$(jobline smoke_metrics); P4=$(jobline probe4); s="$(states "$J,$M,$P4")"
  if live "$s"; then echo "PENDING $J $M $P4"; exit 0; fi
  [ "$(echo "$s" | tr ' ' '\n' | grep -c COMPLETED)" = 3 ] || { echo "smoke failed: $s (logs $O/logs)" >&2; exit 1; }
  T=$(remote "awk -F'\t' -v n=$((SMOKE_TASK + 2)) 'NR==n{print \$2}' $IDX")
  ECHO=$(remote "cat $O/smoke/echo/$T.tsv"); echo "$ECHO" >&2
  echo "$ECHO" | awk -F'\t' '$3=="read_length"||$3=="platform_id"{if($5==$6)bad=1} END{exit bad}' \
    || { echo "gate (a) failed: arm B fed the original read length or platform" >&2; exit 1; }
  R=$(remote "python3 -c \"import json;p=json.load(open('$O/smoke/parts/$T.json'));print([x for x in p if x['arm']=='A'][0]['a_repro_r'])\"")
  awk -v r="$R" 'BEGIN{exit !(r >= 0.999)}' || { echo "gate (b) failed: A re-predicted r $R" >&2; exit 1; }
  SEC=$(remote "grep -o 'chr21: [0-9]* bins, 2 arms in [0-9.]* s' $O/logs/t406_cf_probe4_${P4}_$SMOKE_TASK.out" | awk '{print $7}')
  MS=$(remote "sacct -S 2026-12-01 -j $M -X -n -o ElapsedRaw" | awk '{s+=$1} END{print s}')
  # predict: chr21 is 1,868,399 of the 17,632,200 bins of chr1+chr8+chr21 (x 9.437); 3 smoke arms
  # + 300 s venv setup; 4 CPUs. metrics: smoke elapsed x 3, 2 CPUs.
  read -r PT PROJ <<< "$(awk -v s="$SEC" -v m="$MS" -v n=$N 'BEGIN{t=s*9.437+300;
    printf "%d %.1f", t, n*(t*4 + m*3*2)/3600}')"
  echo "probe chr21 2 arms 4 CPUs ${SEC} s; metrics ${MS} s; projected ${PROJ} CPU-h (budget $BUDGET)" >&2
  awk -v p="$PROJ" -v b=$BUDGET 'BEGIN{exit !(p <= b)}' || { echo "gate (c) failed: $PROJ CPU-h > $BUDGET" >&2; exit 1; }
  TL=$(( (PT * 5 / 2) / 60 + 15 ))   # x2.5: the 8-CPU smoke node ran 1.7x slower than the probe
  A=$(sb "--job-name=t406_cf_pred --time=$TL --cpus-per-task=4 --mem=16000M $EXCL --array=0-$((N - 1))%12 \
      --output=$O/logs/%x_%A_%a.out $O/submit_cf.sh predict $O/code $KIT $PARGS --out $O/pred --arms B,C")
  B=$(sb "--job-name=t406_cf_met --time=1:00:00 --cpus-per-task=2 --mem=16000M $EXCL --array=0-$((N - 1))%12 \
      --dependency=afterany:$A --output=$O/logs/%x_%A_%a.out $O/submit_cf.sh metrics $O/code $KIT \
      --index $IDX --pred $O/pred --out $O/metrics")
  printf 'projection_cpu_h\t%s\npredict\t%s\nmetrics\t%s\n' "$PROJ" "$A" "$B" >> JOBS.txt
  echo "PENDING $A $B"; exit 0
fi

# 3. pull
A=$(jobline predict); B=$(jobline metrics)
n=$(remote "ls $O/metrics/parts 2>/dev/null | grep -c '\.json$'" || true)
if [ "${n:-0}" -lt "$N" ] && live "$(states "$A,$B")"; then echo "PENDING $A $B"; exit 0; fi
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
rsync -a -e 'ssh -o BatchMode=yes' "$H:$O/metrics/parts/" "$TMP/parts/"
rsync -a -e 'ssh -o BatchMode=yes' "$H:$O/pred/echo/" "$TMP/echo/" || true
IDS="$(jobline smoke),$(jobline smoke_metrics),$(jobline probe4),$A,$B"
COST=$(remote "sacct -S 2026-12-01 -j $IDS -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
grep -q '^cost_cpu_h' JOBS.txt || printf 'cost_cpu_h\t%s\n' "$COST" >> JOBS.txt
echo "PULLED $(ls "$TMP/parts" | wc -l | tr -d ' ') files; measured cost $COST CPU-h (sacct ElapsedRaw x AllocCPUS)" >&2
PYTHONPATH="$REPO/src:$REPO" "$PY" "$REPO/tools/t406/cf_predict.py" collect --parts "$TMP/parts" --out . --expected $N
