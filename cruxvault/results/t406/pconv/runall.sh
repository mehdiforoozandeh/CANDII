#!/bin/bash
# t406 F3: the count -> -log10 p conversion taken apart on the sparse validation set (inference only,
# no training, no blind file read). Rebuilds this folder:   bash runall.sh   (no arguments; Fir only;
# every step skips when its output or its JOBS.txt line exists; no job in JOBS.txt is resubmitted)
# Tools: tools/t406/pconv.py, tools/t406/pconv_infer.py; job body: job.sh (this folder). Steps:
#   0. code    $CODE absent: frozen copy of tools/t406 and job.sh; tracks.txt (the 43 fair-protocol
#              sparse targets) and tracks_chip.txt (the 42 ChIP-seq ones), sorted
#   1. submit  avgctl (class-average training control); ladder smoke (C02M22, chr21, afterok avgctl);
#              ladder array (43, afterok smoke); infer array (42, chr21); iscore array (aftercorr infer)
#   2. pull    rows, control quality and checks; pconv collect writes the tables here
#   3. cost (sacct), MANIFEST.tsv
# Cluster outputs: /scratch/mforooz/t406/F3/. ssh exit 69/255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=/Users/mforooz/miniforge3/envs/candii/bin/python
H=fir
R=/scratch/mforooz/t406/F3
CODE=$R/code
FAIR_COV=/scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair/covariates.tsv
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --exclude=$EXCL"
remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
record() { printf '%s\t%s\n' "$1" "$2" >> JOBS.txt; }
sb() { local j; j=$(remote "sbatch --parsable $SB $1"); echo "${j%%;*}"; }
states() { { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-10 -j $1 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }

# 0. code
if ! remote "test -f $CODE/tools/t406/pconv.py"; then
  remote "mkdir -p $CODE/tools/t406 $R/logs"
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$CODE/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' job.sh "$H:$CODE/"
  remote "awk -F'\t' 'NR>1{print \$1}' $FAIR_COV | sort > $R/tracks.txt && \
          awk -F'\t' 'NR>1 && \$2==\"chip\"{print \$1}' $FAIR_COV | sort > $R/tracks_chip.txt"
  echo "0 code: frozen copy at $CODE; $(remote "wc -l < $R/tracks.txt") targets, $(remote "wc -l < $R/tracks_chip.txt") ChIP-seq" >&2
fi
N=$(remote "wc -l < $R/tracks.txt" | tr -d ' '); NC=$(remote "wc -l < $R/tracks_chip.txt" | tr -d ' ')

# 1. submit (all at once, gated by dependencies)
if [ -z "$(jobline ladder)" ]; then
  A=$(sb "--job-name=t406_f3_avg --time=4:00:00 --cpus-per-task=2 --mem=16000M --output=$R/logs/%x_%j.out $CODE/job.sh avgctl")
  record avgctl "$A"
  S=$(sb "--job-name=t406_f3_smoke --time=0:45:00 --cpus-per-task=2 --mem=8000M --dependency=afterok:$A \
      --output=$R/logs/%x_%j.out $CODE/job.sh ladder chr21")
  record smoke_ladder "$S"
  L=$(sb "--job-name=t406_f3_ladder --time=10:00:00 --cpus-per-task=2 --mem=8000M --dependency=afterok:$S \
      --array=0-$((N - 1))%12 --output=$R/logs/%x_%A_%a.out $CODE/job.sh ladder")
  record ladder "$L"
  I=$(sb "--job-name=t406_f3_infer --time=1:30:00 --cpus-per-task=4 --mem=16000M --array=0-$((NC - 1))%12 \
      --output=$R/logs/%x_%A_%a.out $CODE/job.sh infer")
  record infer "$I"
  Q=$(sb "--job-name=t406_f3_iscore --time=0:45:00 --cpus-per-task=2 --mem=8000M --dependency=aftercorr:$I \
      --array=0-$((NC - 1))%12 --output=$R/logs/%x_%A_%a.out $CODE/job.sh iscore")
  record iscore "$Q"
  echo "PENDING $A $S $L $I $Q"; exit 0
fi

# 1b. the ladder array ran out of memory at 8000M in the final full-genome check (14 of 14 started
#     tasks; the rest were cancelled): one rerun of the whole array at 24000M, recorded as ladder_mem
if [ -z "$(jobline ladder_mem)" ]; then
  L2=$(sb "--job-name=t406_f3_ladder --time=2:00:00 --cpus-per-task=2 --mem=24000M \
      --array=0-$((N - 1))%12 --output=$R/logs/%x_%A_%a.out $CODE/job.sh ladder")
  record ladder_mem "$L2"
  echo "PENDING $L2"; exit 0
fi

# 1c. truth-matched settings (foreman note after round F1, 2026-12-10): a second frozen code copy
#     $R/code_tm (the first copy is never refreshed) and a 43-task array of pconv ladder --set tm
if [ -z "$(jobline ladder_tm)" ]; then
  remote "mkdir -p $R/code_tm/tools/t406"
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$R/code_tm/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' job.sh "$H:$R/code_tm/"
  T2=$(sb "--job-name=t406_f3_tm --time=1:30:00 --cpus-per-task=2 --mem=24000M --export=ALL,CODE=$R/code_tm \
      --array=0-$((N - 1))%12 --output=$R/logs/%x_%A_%a.out $R/code_tm/job.sh ladder_tm")
  record ladder_tm "$T2"
  echo "PENDING $T2"; exit 0
fi

# 2. pull
IDS="$(jobline avgctl),$(jobline smoke_ladder),$(jobline ladder),$(jobline ladder_mem),$(jobline ladder_tm),$(jobline infer),$(jobline iscore)"
s="$(states "$IDS")"
if live "$s"; then echo "PENDING $IDS"; exit 0; fi
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
for d in ladder ladder_tm iscore; do
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/$d/" "$TMP/$d/"
done
rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/avg_control.controls.tsv" avg_controls.tsv
rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/infer/" --include='*.json' --exclude='*' "$TMP/infer/"
PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t406.pconv collect --rows "$TMP/ladder" --out .
mkdir -p infer tm
PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t406.pconv collect --rows "$TMP/ladder_tm" --out tm
PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t406.pconv collect --rows "$TMP/iscore" --out infer
cat "$TMP"/infer/*.json > infer/fed_rows.jsonl

# 3. cost and manifest
if ! grep -q '^cost_cpu_h' JOBS.txt; then
  COST=$(remote "sacct -S 2026-12-10 -j $IDS -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
  record cost_cpu_h "$COST"
fi
find . -type f ! -name MANIFEST.tsv ! -name REPORT.md ! -name runall.sh ! -name job.sh ! -name JOBS.txt | sort | \
  while read -r f; do printf '%s\t%s\n' "$f" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done > MANIFEST.tsv
echo "done: $(wc -l < MANIFEST.tsv) files in MANIFEST.tsv"
