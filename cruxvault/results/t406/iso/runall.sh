#!/bin/bash
# t406 E4: per-mark-group isotonic height calibration of the fair rendering (arm fair_iso), re-scoring
# only. Rebuilds this folder:   bash runall.sh   (no arguments; Fir only; every step skips when its
# output or its JOBS.txt line exists; no job listed in JOBS.txt is ever resubmitted)
# Tool: tools/t406/iso.py; job body: job.sh (this folder). Inputs from ../recipe: targets_sparse.tsv,
# targets_pefold.tsv, grid_sparse.tsv (fair_shrink rho), recipe_per_target.tsv (second-method check).
#   0. code     $CODE absent: frozen copy of tools/t406, job.sh and the ../recipe inputs (never refreshed)
#   1. submit   sample (43-task array) -> fit (afterok) -> apply (57-task array, afterok), with a
#               30-minute progress check on the first task of each array
#   2. pull     apply rows and fit_iso.tsv; iso.py collect writes the tables and ISO.md; `PENDING <ids>`
#               while a job lives
#   3. cost, MANIFEST.tsv (written when absent, then every row re-hashed)
# Cluster outputs: /scratch/mforooz/t406/iso/. ssh exit 69/255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=/Users/mforooz/miniforge3/envs/candii/bin/python
H=fir
R=/scratch/mforooz/t406/iso
CODE=$R/code
RC=../recipe
NS=43; NP=14
SB="--account=def-maxwl --gres=none"
remote() {  # remote <command>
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
if ! remote "test -f $CODE/tools/t406/iso.py"; then
  remote "mkdir -p $CODE/tools/t406 $R/logs"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/__init__.py" "$H:$CODE/tools/" 2>/dev/null || true
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$CODE/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' job.sh $RC/targets_sparse.tsv $RC/targets_pefold.tsv \
    $RC/grid_sparse.tsv "$H:$CODE/"
  echo "0 code: frozen copy at $CODE" >&2
fi
# 1. submit
if [ -z "$(jobline sample)" ]; then
  S=$(sb "--job-name=t406_e4_sample --time=0:45:00 --cpus-per-task=4 --mem=16000M \
    --array=0-$((NS - 1))%12 --output=$R/logs/%x_%A_%a.out $CODE/job.sh sample $CODE")
  record sample "$S"
  record progress_sample "$(sb "--job-name=t406_e4_progress --time=0:40:00 --cpus-per-task=1 \
    --mem=1000M --dependency=after:${S}_0 --output=$R/logs/%x_%j.out \
    $CODE/job.sh progress $R/logs/t406_e4_sample_${S}_0.out wrote 1")"
  F=$(sb "--job-name=t406_e4_fit --time=1:00:00 --cpus-per-task=4 --mem=16000M \
    --dependency=afterok:$S --output=$R/logs/%x_%j.out $CODE/job.sh fit $CODE")
  record fit "$F"
  A=$(sb "--job-name=t406_e4_apply --time=1:30:00 --cpus-per-task=5 --mem=20000M \
    --array=0-$((NS + NP - 1))%12 --dependency=afterok:$F --output=$R/logs/%x_%A_%a.out \
    $CODE/job.sh apply $CODE")
  record apply "$A"
  record progress_apply "$(sb "--job-name=t406_e4_progress --time=0:40:00 --cpus-per-task=1 \
    --mem=1000M --dependency=after:${A}_0 --output=$R/logs/%x_%j.out \
    $CODE/job.sh progress $R/logs/t406_e4_apply_${A}_0.out fair_iso: 1")"
fi
# 2. pull and collect
IDS="$(jobline sample),$(jobline fit),$(jobline apply)"
NA=$(remote "ls $R/apply 2>/dev/null | grep -c '\.tsv$'" || true)
if [ "${NA:-0}" -lt $((NS + NP)) ]; then
  if live "$(states "$IDS")"; then echo "PENDING ${IDS//,/ }"; exit 0; fi
  echo "no live job and ${NA:-0} of $((NS + NP)) apply rows; see $R/logs" >&2; exit 1
fi
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/apply/" "$TMP/apply/"
rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/maps/fit_iso.tsv" .
PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t406.iso collect --apply-dir "$TMP/apply" \
  --fit-tsv fit_iso.tsv --recipe-pt $RC/recipe_per_target.tsv --out . --expected-pefold $NP
# 3. cost and manifest
if ! grep -q '^cost_cpu_h' JOBS.txt; then
  ALL=$(awk -F'\t' '$1 !~ /^cost_/ && $2 ~ /^[0-9]+$/{printf "%s%s", s, $2; s=","}' JOBS.txt)
  COST=$(remote "sacct -S 2026-12-10 -j $ALL -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
  printf 'cost_cpu_h\t%s\n' "$COST" >> JOBS.txt
  echo "measured cost $COST CPU-h (sacct ElapsedRaw x AllocCPUS over every JOBS.txt id)" >&2
fi
OUTS=(ISO.md iso_summary.tsv iso_effects.tsv iso_arms.tsv iso_per_target.tsv fit_iso.tsv JOBS.txt)
if [ ! -s MANIFEST.tsv ]; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'maps\t\t\tfir:%s/maps\n' "$R"
    printf 'sub\t\t\tfir:%s/sub\n' "$R"; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
