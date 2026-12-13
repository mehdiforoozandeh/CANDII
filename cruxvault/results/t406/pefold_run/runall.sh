#!/bin/bash
# t406 PF2: fold-0 training, the fair prediction of the 14 PE fold targets, their scoring, the
# self-check on the 43 stored fair sparse tracks, and the proxy verdict (PROXY.md). Rebuilds this
# folder:   bash runall.sh     (no arguments; Fir only; every step skips when its output or its
# JOBS.txt line exists; no job listed in JOBS.txt is ever resubmitted)
# Tool: tools/t406/pefold_score.py; job body and submitter: slurm/t406/submit_pefold.sh. Steps:
#   0. code     $CODE absent: the frozen per-chunk code copy (tools/t406, the two job scripts, the
#               five fold configs, fold_members.tsv). Never deploy.sh, never refreshed.
#   0b. links   $R/eval/eic_v1_3_2_pf<j> -> pf<j> (j = 0 to 4): train.py's held-out batches read
#               <tables>/../../eval/<tables name>/evalset.json, and PF1a wrote eval/pf<j>/. Smoke
#               9407697 (key `smoke`) failed on this path; the rerun has the key `smoke2`.
#   1. smoke    no `smoke2` line: the 20-step training smoke of fold 0. No `selfcheck` line: the
#               self-check job (independent of training). Then `PENDING`.
#   2. train    no `train_pf0` line: the smoke must be COMPLETED and pass (a) CAPPED at 160 windows
#               with 20 finite losses, (b) run.json reads the fold-0 Average, (c) the projected
#               cost (training from the smoke's per-step time x 20,000 steps x 12 CPUs; prediction
#               14 x 11.2 CPU-h, FAIR.md; scoring 40) <= CAP. Then the fold-0 training and its
#               progress job. Only fold 0: pf1-pf4 are chunk A1's, after the proxy verdict.
#   2b. chain   no `predict` line: `fair_protocol cov` (login node), the prediction array
#               (afterok on the training), its progress job, the scoring array (aftercorr).
#   3. pull     selfcheck_sparse.tsv when the self-check job ended; the 28 rows of
#               $ENTRY/rows when all exist, then `pefold_score collect` writes proxy_per_target.tsv,
#               proxy_summary.tsv, proxy_effects.tsv and PROXY.md. Last line `PULLED <n> files`,
#               or `PENDING <ids>` while a job lives.
# Every JOBS.txt line is mirrored to Fir $C/JOBS.txt, which submit_pefold.sh train reads.
# Outputs on Fir: /scratch/mforooz/t406/pefold/{PF2,runs/pf0/seed0}, the entry
# /scratch/mforooz/t406/entry/pefold_pf0_seed0. ssh exit 69/255: `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
R=/scratch/mforooz/t406/pefold
C=$R/PF2
CODE=$C/code
SUBMIT="bash $CODE/slurm/t406/submit_pefold.sh"
ENTRY=/scratch/mforooz/t406/entry/pefold_pf0_seed0
N=14; CAP=350; PRED_CPUH=11.2; SCORE_CPUH=40; STEPS=20000
AVG0=$R/aux/eic_v1_3_2_pf0_average.h5

remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
record() {  # record <"key\tid" lines>: append, then mirror JOBS.txt to Fir
  printf '%s\n' "$1" | grep -E $'^[^\t ]+\t[^\t ]+$' >> JOBS.txt
  rsync -a -e 'ssh -o BatchMode=yes' JOBS.txt "$H:$C/JOBS.txt"
}
# sacct on Fir lists nothing for a job that never started: squeue first, then sacct
states() { { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-09 -j $1 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }

# 0. code
if ! remote "test -f $CODE/tools/t406/pefold_score.py"; then
  remote "mkdir -p $CODE/tools/t406 $CODE/slurm/t406 $CODE/tools/minicandi/configs/t406 $C/logs"
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$CODE/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/submit_pefold.sh" \
    "$REPO/slurm/t406/submit_fair_val.sh" "$H:$CODE/slurm/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO"/tools/minicandi/configs/t406/combo_w2x_ext_pf[0-4].json \
    "$H:$CODE/tools/minicandi/configs/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' ../pefold/fold_members.tsv "$H:$CODE/"
  echo "0 code: frozen copy at $CODE" >&2
fi

# 0b. eval-set links for train.py's held-out batches
for j in 0 1 2 3 4; do
  remote "test -e $R/eval/eic_v1_3_2_pf$j || ln -s pf$j $R/eval/eic_v1_3_2_pf$j"
done

# 1. smoke and self-check
if [ -z "$(jobline smoke2)" ] || [ -z "$(jobline selfcheck)" ]; then
  [ -n "$(jobline smoke2)" ] || record "$(remote "$SUBMIT smoke" | awk -F'\t' -v OFS='\t' '$1=="smoke"{$1="smoke2"} 1')"
  [ -n "$(jobline selfcheck)" ] || record "$(remote "$SUBMIT selfcheck")"
  echo "PENDING $(jobline smoke2) $(jobline selfcheck)"; exit 0
fi

# 2. gates, then the fold-0 training
if [ -z "$(jobline train_pf0)" ]; then
  J=$(jobline smoke2); s="$(states "$J")"
  if live "$s"; then echo "PENDING $J"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *) echo "smoke $J failed: $s (log $C/smoke_run/train_$J.out)" >&2; exit 1 ;; esac
  TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$C/smoke_run/log.jsonl" "$H:$C/smoke_run/run.json" \
    "$H:$C/smoke_run/CAPPED" "$TMP/"
  SCPU=$(remote "sacct -S 2026-12-09 -j $J -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.2f", s/3600}')
  read -r TRAIN_PROJ TOTAL <<< "$("$PY" - "$TMP" "$AVG0" "$STEPS" "$N" "$PRED_CPUH" "$SCORE_CPUH" <<'EOF'
import json, math, sys
d, avg0, steps, n, pred, score = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
log = [json.loads(l) for l in open(f"{d}/log.jsonl") if '"loss"' in l]
cap = json.load(open(f"{d}/CAPPED"))
cfg = json.load(open(f"{d}/run.json"))["config"]
ok_a = cap["windows_seen"] == 160 and len(log) >= 20 and all(math.isfinite(r["loss"]) for r in log)
ok_b = cfg["average_h5"] == avg0
w = {r["step"]: r["wall_seconds"] for r in log}
sps = (w[19] - w[2]) / 17
train = steps * sps * 12 / 3600
total = train + n * pred + score
print(f"smoke: {len(log)} logged steps, losses {log[0]['loss']:.4f} -> {log[-1]['loss']:.4f}, "
      f"{sps:.3f} s/step; gate (a) {'pass' if ok_a else 'FAIL'}, (b) {'pass' if ok_b else 'FAIL'}",
      file=sys.stderr)
if not (ok_a and ok_b):
    sys.exit(1)
print(f"{train:.1f} {total:.1f}")
EOF
)" || { echo "smoke gate failed" >&2; exit 1; }
  echo "projected: training $TRAIN_PROJ CPU-h (recorded t401 training 62.5), total $TOTAL CPU-h (cap $CAP); smoke used $SCPU CPU-h" >&2
  awk -v p="$TOTAL" -v b=$CAP 'BEGIN{exit !(p <= b)}' || { echo "gate (c) failed: $TOTAL > $CAP" >&2; exit 1; }
  printf 'smoke_cpu_h\t%s\nprojection_train_cpu_h\t%s\nprojection_total_cpu_h\t%s\n' "$SCPU" "$TRAIN_PROJ" "$TOTAL" >> JOBS.txt
  record "$(remote "$SUBMIT train 0")"
fi

# 2b. the prediction and scoring chain
if [ -z "$(jobline predict)" ]; then
  T=$(jobline train_pf0); s="$(states "$T")"
  live "$s" || { echo "training $T is not live ($s): chain it by hand from its DONE run" >&2; exit 1; }
  record "$(remote "$SUBMIT chain $T")"
  echo "PENDING $T $(jobline predict) $(jobline score)"; exit 0
fi

# 3. pull
n=0; FRESH=0
if [ ! -s selfcheck_sparse.tsv ]; then
  S=$(jobline selfcheck)
  if ! live "$(states "$S")" && remote "test -s $C/selfcheck_sparse.tsv"; then
    rsync -a -e 'ssh -o BatchMode=yes' "$H:$C/selfcheck_sparse.tsv" selfcheck_sparse.tsv
    FRESH=1
    awk -F'\t' 'NR>1{n++; if($NF+0>m){m=$NF+0; t=$1}} END{printf "self-check: %d tracks, worst abs diff %.2e (%s)\n", n, m, t}' \
      selfcheck_sparse.tsv >&2
  fi
fi
IDS="$(jobline train_pf0),$(jobline predict),$(jobline score)"
DONE_SUMMARY=0
[ -s proxy_summary.tsv ] && awk -F'\t' '$1=="verdict_proxy" && $2!="incomplete"{f=1} END{exit !f}' proxy_summary.tsv && DONE_SUMMARY=1
if [ "$DONE_SUMMARY" = 0 ] || [ "$FRESH" = 1 ]; then
  NR=$(remote "ls $ENTRY/rows/ 2>/dev/null | grep -c '_.*\.tsv$'" || true)
  if [ "${NR:-0}" -lt $((2 * N)) ]; then
    s="$(states "$IDS")"
    if live "$s"; then echo "PENDING ${IDS//,/ }"; exit 0; fi
    echo "no live job and $NR of $((2 * N)) rows in $ENTRY/rows ($s); see $C/logs" >&2; exit 1
  fi
  TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$ENTRY/rows/" "$TMP/rows/"
  PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t406.pefold_score collect --rows "$TMP/rows" \
    --members ../pefold/fold_members.tsv --out . --expected $N
  if ! grep -q '^cost_cpu_h' JOBS.txt; then
    ALL="$(jobline smoke),$(jobline smoke2),$(jobline selfcheck),$IDS"
    COST=$(remote "sacct -S 2026-12-09 -j $ALL -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
    printf 'cost_cpu_h\t%s\n' "$COST" >> JOBS.txt
    echo "measured cost $COST CPU-h (sacct ElapsedRaw x AllocCPUS)" >&2
  fi
fi
for f in proxy_per_target.tsv proxy_summary.tsv proxy_effects.tsv selfcheck_sparse.tsv PROXY.md; do
  if [ -s "$f" ]; then n=$((n + 1)); fi
done
echo "PULLED $n files"
