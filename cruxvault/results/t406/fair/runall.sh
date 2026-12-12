#!/bin/bash
# t406 FP: the EIC-fair protocol on the 43 sparse validation targets (t401 seed 0), genome-wide.
# Rebuilds this folder:   bash runall.sh     (no arguments; Fir only; never resubmits)
# Tool: tools/t406/fair_protocol.py; job body: slurm/t406/submit_fair_val.sh. Steps, by JOBS.txt:
#   1. no `smoke` line: copy tools/t406 to $O/code (frozen from here on), then the smoke: target
#      C09M20 (broad histone) on chr21 under the fair protocol (both passes), 4 CPUs.
#   2. no `predict` line: the smoke must be COMPLETED and pass (a) its done record shows fed
#      log2_depth = log2(50 M), lambda route predicted_control and a finite control > 0; (b) the
#      projected cost <= BUDGET CPU-h (chr21 seconds x 66.1 genome factor + 300 s setup, 4 CPUs,
#      43 targets; scoring 43 x 0.2 h x 7 CPUs). Then: `fair_protocol cov` on the login node writes
#      $ENTRY/covariates.tsv, the predict array (0-42%12), the score array (aftercorr, validation
#      board, score_ext.py run as run_score.sh submit does) and the collect job (afterany).
#   3. pull: the fair and S1 boards, the done records; `fair_protocol collect` writes
#      fair_val_per_target.tsv and fair_val_summary.tsv here. Last line `PULLED <n> files`.
# Outputs on Fir: /scratch/mforooz/t406/FP/{code,smoke,pred,logs}, the entry under
# /scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair. ssh exit 69/255: `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
O=/scratch/mforooz/t406/FP
KIT=/project/def-maxwl/mforooz/onion_kit/T399
RUN=/project/def-maxwl/mforooz/ONION/runs_t401/rcp_combo_w2x_unet_ext/seed0
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EV=/scratch/mforooz/t406/sparse/evalset_sparse.json
SCORER=/scratch/mforooz/t399/entry/code
ENTRY=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair
S1_ENTRY=/scratch/mforooz/t406/entry/val_t401_seed0_sparse
N=43; SMOKE_TRACK=C09M20; BUDGET=800
EXCL=--exclude=fc10713,fc10715,fc30238
PARGS="--run $RUN --tables $TABLES --stats-tables $TABLES --evalset $EV --split val"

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
states() { { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-08 -j $1 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }
sb() { remote "cd $O && sbatch --parsable $*" | cut -d';' -f1; }

# 1. smoke
if [ -z "$(jobline smoke)" ]; then
  remote "mkdir -p $O/code/tools/t406 $O/logs"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$O/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/submit_fair_val.sh" "$H:$O/submit_fair_val.sh"
  J=$(sb "--job-name=t406_fp_smoke --time=1:00:00 --cpus-per-task=4 --mem=16000M $EXCL \
      --output=$O/logs/%x_%j.out $O/submit_fair_val.sh predict $O/code $KIT $PARGS --out $O/smoke \
      --track $SMOKE_TRACK --chroms chr21")
  printf 'smoke\t%s\n' "$J" >> JOBS.txt
  echo "PENDING $J"; exit 0
fi

# 2. gates, then the arrays
if [ -z "$(jobline predict)" ]; then
  J=$(jobline smoke); s="$(states "$J")"
  if live "$s"; then echo "PENDING $J"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *) echo "smoke $J failed: $s (log $O/logs/t406_fp_smoke_$J.out)" >&2; exit 1 ;; esac
  remote "grep -E \"original C'|fair C'| route |chr21:\" $O/logs/t406_fp_smoke_$J.out" >&2 || true
  REC=$(remote "cat $O/smoke/done/$SMOKE_TRACK.json")
  echo "$REC" | "$PY" -c "import json,math,sys; r=json.load(sys.stdin); \
ok=abs(r['fed'][0]-math.log2(5e7))<1e-3 and r['lambda_route']=='predicted_control' \
and r['control_finite'] and r['control_min']>0; print('gate (a)', 'pass' if ok else 'FAIL', \
'changed', r['changed_excl_depth'], 'setup', r['setup'], file=sys.stderr); sys.exit(0 if ok else 1)" \
    || { echo "gate (a) failed" >&2; exit 1; }
  SEC=$(remote "grep -o 'chr21: [0-9]* bins, 2 passes in [0-9.]* s' $O/logs/t406_fp_smoke_$J.out" | awk '{print $7}')
  # chr21 is 1,868,399 of the 123,5xx,xxx challenge bins of the dataset grid (x 66.1)
  read -r PT PROJ <<< "$(awk -v s="$SEC" -v n=$N 'BEGIN{t=s*66.1+300;
    printf "%d %.1f", t, n*(t*4)/3600 + n*0.2*7}')"
  echo "smoke chr21 2 passes ${SEC} s on 4 CPUs; projected ${PROJ} CPU-h (budget $BUDGET)" >&2
  awk -v p="$PROJ" -v b=$BUDGET 'BEGIN{exit !(p <= b)}' || { echo "gate (b) failed: $PROJ > $BUDGET" >&2; exit 1; }
  TL=$(( PT * 2 / 60 + 30 ))
  remote "mkdir -p $ENTRY/logs && cd $O/code && python3 tools/t406/fair_protocol.py cov --tables $TABLES \
    --stats-tables $TABLES --evalset $EV --split val --pred $O/pred --out $ENTRY/covariates.tsv" >&2
  NC=$(remote "awk 'NR>1' $ENTRY/covariates.tsv | wc -l" | tr -d ' ')
  [ "$NC" = "$N" ] || { echo "covariates.tsv has $NC rows, want $N" >&2; exit 1; }
  A=$(sb "--job-name=t406_fp_pred --time=$TL --cpus-per-task=4 --mem=16000M $EXCL --array=0-$((N - 1))%12 \
      --output=$O/logs/%x_%A_%a.out $O/submit_fair_val.sh predict $O/code $KIT $PARGS --out $O/pred")
  B=$(sb "--job-name=t406_fp_score --time=1:00:00 --cpus-per-task=7 --mem=24G $EXCL --array=0-$((N - 1))%12 \
      --dependency=aftercorr:$A --output=$O/logs/%x_%A_%a.out $O/submit_fair_val.sh score $O/code \
      $SCORER validation $O/pred $ENTRY/covariates.tsv $ENTRY")
  C=$(sb "--job-name=t406_fp_collect --time=0:30:00 --cpus-per-task=2 --mem=8G $EXCL \
      --dependency=afterany:$B --output=$O/logs/%x_%j.out $O/submit_fair_val.sh collect $O/code \
      $SCORER validation $ENTRY")
  printf 'projection_cpu_h\t%s\npredict\t%s\nscore\t%s\ncollect\t%s\n' "$PROJ" "$A" "$B" "$C" >> JOBS.txt
  echo "PENDING $A $B $C"; exit 0
fi

# 3. pull
A=$(jobline predict); B=$(jobline score); C=$(jobline collect)
if ! remote "test -s $ENTRY/board_validation.tsv"; then
  s="$(states "$A,$B,$C")"
  if live "$s"; then echo "PENDING $A $B $C"; exit 0; fi
  echo "no live job and no $ENTRY/board_validation.tsv ($s); see $O/logs" >&2; exit 1
fi
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
rsync -a -e 'ssh -o BatchMode=yes' "$H:$ENTRY/board_validation.tsv" "$TMP/fair.tsv"
rsync -a -e 'ssh -o BatchMode=yes' "$H:$S1_ENTRY/board_validation.tsv" "$TMP/s1.tsv"
rsync -a -e 'ssh -o BatchMode=yes' "$H:$O/pred/done/" "$TMP/done/"
IDS="$(jobline smoke),$A,$B,$C"
COST=$(remote "sacct -S 2026-12-08 -j $IDS -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
grep -q '^cost_cpu_h' JOBS.txt || printf 'cost_cpu_h\t%s\n' "$COST" >> JOBS.txt
echo "measured cost $COST CPU-h (sacct ElapsedRaw x AllocCPUS)" >&2
PYTHONPATH="$REPO/src:$REPO" "$PY" "$REPO/tools/t406/fair_protocol.py" collect --fair-board "$TMP/fair.tsv" \
  --s1-board "$TMP/s1.tsv" --done "$TMP/done" --out . --expected $N
n=0
for f in fair_val_per_target.tsv fair_val_summary.tsv; do [ -s "$f" ] && n=$((n + 1)); done
echo "PULLED $n files"
