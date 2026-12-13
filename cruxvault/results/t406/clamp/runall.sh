#!/bin/bash
# t406 B1: the input clamp diagnostic on the 43 sparse validation targets (t401 seed 0, EIC-fair
# prediction). Rebuilds this folder:   bash runall.sh     (no arguments; Fir only; never resubmits)
# Tool: tools/t406/clamp_diag.py; job body: slurm/t406/submit_clamp.sh. Steps, by JOBS.txt:
#   1. no `smoke` line: copy tools/t406 to $O/code (frozen from here on), then the smoke: task 0
#      (C02M22) on chr21, 2 CPUs.
#   2. no `array` line: the smoke must be COMPLETED and pass (a) its record has bins, a finite
#      gwcorr and finite lam, r per input; (b) the projection <= BUDGET CPU-h (1.5 x (setup s +
#      chr21 loop s x 66.1) x 2 CPUs x 43). Then all 43 fair raw tracks must exist (the fair arrays
#      9296980-9296982 are never resubmitted here); while one is missing: `PENDING <fair ids>`.
#      Then the array 0-42%12.
#   3. pull the 43 per-target records; `clamp_diag summarize` writes clamp_per_target.tsv,
#      clamp_summary.tsv and CLAMP.md here. Last line `PULLED <n> files`.
# Outputs on Fir: /scratch/mforooz/t406/pefold/B1/{code,smoke,rows,logs}. ssh exit 69/255: `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
O=/scratch/mforooz/t406/pefold/B1
KIT=/project/def-maxwl/mforooz/onion_kit/T399
CKPT=/project/def-maxwl/mforooz/ONION/runs_t401/rcp_combo_w2x_unet_ext/seed0/ckpt.pt
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EV=/scratch/mforooz/t406/sparse/evalset_sparse.json
FAIR=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/raw
TRUTH=/scratch/mforooz/eicx/val/score_cache
FAIR_IDS=9296980,9296981,9296982
N=43; SMOKE_TASK=0; SMOKE_TRACK=C02M22; BUDGET=20; CPUS=2; MEM=8000M
EXCL=--exclude=fc10713,fc10715,fc30238
TARGS="--evalset $EV --tables $TABLES --ckpt $CKPT --fair-raw $FAIR --truth-cache $TRUTH"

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
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/submit_clamp.sh" "$H:$O/submit_clamp.sh"
  J=$(sb "--job-name=t406_b1_smoke --time=1:00:00 --cpus-per-task=$CPUS --mem=$MEM $EXCL \
      --output=$O/logs/%x_%j.out $O/submit_clamp.sh $O/code $KIT $TARGS --out $O/smoke \
      --chroms chr21")
  [[ "$J" =~ ^[0-9]+$ ]] || { echo "sbatch smoke failed: '$J'" >&2; exit 1; }
  printf 'smoke\t%s\n' "$J" >> JOBS.txt
  echo "PENDING $J"; exit 0
fi

# 2. gates, then the array
if [ -z "$(jobline array)" ]; then
  J=$(jobline smoke); s="$(states "$J")"
  if live "$s"; then echo "PENDING $J"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *) echo "smoke $J failed: $s (log $O/logs/t406_b1_smoke_$J.out)" >&2; exit 1 ;; esac
  REC=$(remote "cat $O/smoke/rows/$SMOKE_TRACK.json")
  PROJ=$(echo "$REC" | "$PY" -c "import json,math,sys; r=json.load(sys.stdin); \
ok=r['n_bins']>0 and math.isfinite(r['gwcorr']) and all(math.isfinite(i['lam']) and math.isfinite(i['r']) for i in r['inputs']); \
p=1.5*(r['setup_seconds']+r['loop_seconds']*66.1)*$CPUS*$N/3600; \
print('gate (a)', 'pass' if ok else 'FAIL', 'bins', r['n_bins'], 'gwcorr', round(r['gwcorr'],4), \
'share_top1', round(r['share_clipped_top1'],4), 'setup', r['setup_seconds'], 's loop', r['loop_seconds'], 's', file=sys.stderr); \
print(f'{p:.1f}'); sys.exit(0 if ok else 1)") || { echo "gate (a) failed" >&2; exit 1; }
  echo "projected $PROJ CPU-h (budget $BUDGET)" >&2
  awk -v p="$PROJ" -v b=$BUDGET 'BEGIN{exit !(p <= b)}' || { echo "gate (b) failed: $PROJ > $BUDGET" >&2; exit 1; }
  NF=$(remote "ls $FAIR/*/*.npy.json 2>/dev/null | wc -l" | tr -d ' ')
  if [ "$NF" != "$N" ]; then echo "fair raw tracks $NF of $N" >&2; echo "PENDING $FAIR_IDS"; exit 0; fi
  TL=$(echo "$REC" | "$PY" -c "import json,sys; r=json.load(sys.stdin); \
print(max(30, int(3*(r['setup_seconds']+r['loop_seconds']*66.1)/60)+15))")
  A=$(sb "--job-name=t406_b1_clamp --time=$TL --cpus-per-task=$CPUS --mem=$MEM $EXCL --array=0-$((N - 1))%12 \
      --output=$O/logs/%x_%A_%a.out $O/submit_clamp.sh $O/code $KIT $TARGS --out $O")
  [[ "$A" =~ ^[0-9]+$ ]] || { echo "sbatch array failed: '$A'" >&2; exit 1; }
  printf 'projection_cpu_h\t%s\narray\t%s\n' "$PROJ" "$A" >> JOBS.txt
  echo "PENDING $A"; exit 0
fi

# 3. pull
A=$(jobline array)
NR=$(remote "ls $O/rows/*.json 2>/dev/null | wc -l" | tr -d ' ')
if [ "$NR" != "$N" ]; then
  s="$(states "$A")"
  if live "$s"; then echo "PENDING $A"; exit 0; fi
  R2=$(jobline array_mem)
  if [ -z "$R2" ]; then
    # one rerun of the failed tasks (OUT_OF_MEMORY at 8000M) at 24000M; never the completed ones
    FAILED=$(remote "sacct -S 2026-12-08 -j $A -X -n -P -o JobID,State" | awk -F'|' '$2!="COMPLETED"{split($1,a,"_"); printf "%s%s", c, a[2]; c=","}')
    [ -n "$FAILED" ] || { echo "no failed task found in $A" >&2; exit 1; }
    R2=$(sb "--job-name=t406_b1_clamp_mem --time=1:00:00 --cpus-per-task=$CPUS --mem=24000M $EXCL --array=$FAILED%12 \
        --output=$O/logs/%x_%A_%a.out $O/submit_clamp.sh $O/code $KIT $TARGS --out $O")
    [[ "$R2" =~ ^[0-9]+$ ]] || { echo "sbatch rerun failed: '$R2'" >&2; exit 1; }
    printf 'array_mem\t%s\nrerun_tasks\t%s\n' "$R2" "$FAILED" >> JOBS.txt
    echo "PENDING $R2"; exit 0
  fi
  s="$(states "$R2")"
  if live "$s"; then echo "PENDING $R2"; exit 0; fi
  echo "no live job and $NR of $N records ($s); see $O/logs" >&2; exit 1
fi
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
rsync -a -e 'ssh -o BatchMode=yes' "$H:$O/rows/" "$TMP/rows/"
IDS="$(jobline smoke),$A${R2:+,$R2}"
COST=$(remote "sacct -S 2026-12-08 -j $IDS -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
grep -q '^cost_cpu_h' JOBS.txt || printf 'cost_cpu_h\t%s\n' "$COST" >> JOBS.txt
echo "measured cost $COST CPU-h (sacct ElapsedRaw x AllocCPUS)" >&2
PYTHONPATH="$REPO/src:$REPO:$REPO/tools" "$PY" "$REPO/tools/t406/clamp_diag.py" summarize --rows "$TMP/rows" \
  --out . --expected $N
n=0
for f in clamp_per_target.tsv clamp_summary.tsv CLAMP.md; do [ -s "$f" ] && n=$((n + 1)); done
echo "PULLED $n files"
