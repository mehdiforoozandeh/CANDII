#!/bin/bash
# t406 E1: three re-scoring-only correlation leads against the fair-protocol baseline (sparse
# validation, 43 targets; PE fold, 14 targets). Rules and gate: tools/t406/corrfix.py docstring.
# Rebuilds this folder:   bash runall.sh     (no arguments; Fir only; skip-if-exists; no job listed
# in JOBS.txt is ever resubmitted). Steps:
#   0. tasks    tasks.tsv absent: corrfix tasks (laptop) from ../sparse/tracks_sparse.tsv and
#               ../pefold/fold_members.tsv.
#   1. smoke    no `smoke` line: freeze the code copy at $O/code (tools/t406, never refreshed after
#               this), then task 0 (sparse C02M22) as one job. `PENDING`.
#   2. array    no `array` line: the smoke must be COMPLETED, its base gwcorr must equal the fair
#               board's within 0.002, and its k = 1 recompute must match the stored raw track
#               within 1e-3. Then the array 1-56 (%12). `PENDING`.
#   3. pull     when all 57 row files exist: corrfix_rows.tsv, corrfix_checks.tsv, then corrfix
#               collect writes the arm tables here when arm_verdicts.tsv is absent; cost_cpu_h
#               goes to JOBS.txt. The Fir code copy was built from commit af051ee2 (JOBS.txt).
#   4. manifest MANIFEST.tsv when absent, then re-hash every row.
# Outputs on Fir: /scratch/mforooz/t406/corrfix/{code,rows,logs}. ssh exit 69/255: `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
export PYTHONPATH=$REPO/src:$REPO
H=fir
O=/scratch/mforooz/t406/corrfix
N=57
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py'
SB="--parsable --account=def-maxwl --gres=none --exclude=fc10713,fc10715,fc30238 --cpus-per-task=4 --mem=16000M --time=1:00:00"

remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
states() { { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-10 -j $1 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }
RUN="$ENV; set -euo pipefail; cd $O/code; python -m tools.t406.corrfix job --tasks $O/tasks.tsv --out $O/rows"

# 0. tasks
[ -s tasks.tsv ] || "$PY" -m tools.t406.corrfix tasks --sparse ../sparse/tracks_sparse.tsv \
  --fold ../pefold/fold_members.tsv --out tasks.tsv

# 1. smoke
if [ -z "$(jobline smoke)" ]; then
  remote "mkdir -p $O/code/tools/t406 $O/rows $O/logs"
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$O/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' tasks.tsv "$H:$O/tasks.tsv"
  J=$(remote "sbatch $SB --job-name=t406_e1_smoke --output=$O/logs/%x_%j.out --wrap='$RUN --task 0'")
  printf 'smoke\t%s\n' "$J" >> JOBS.txt
  echo "PENDING $J"; exit 0
fi

# 2. array
if [ -z "$(jobline array)" ]; then
  J=$(jobline smoke); s="$(states "$J")"
  if live "$s"; then echo "PENDING $J"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *) echo "smoke $J failed: $s (log $O/logs/t406_e1_smoke_$J.out)" >&2; exit 1 ;; esac
  T=$(awk -F'\t' 'NR==2{print $2}' tasks.tsv)
  B=$(remote "awk -F'\t' '\$7==\"base\" && \$8==\"official\"{print \$10}' $O/rows/sparse_$T.tsv")
  RC=$(remote "awk -F'\t' 'NR==2{print \$4}' $O/rows/sparse_$T.check.tsv")
  F=$(awk -F'\t' -v t="$T" '$1==t{print $6}' ../fair/fair_val_per_target.tsv)
  awk -v b="$B" -v f="$F" -v r="$RC" 'BEGIN{d=b-f; if(d<0)d=-d; ok=(d<=0.002 && r<=1e-3);
    printf "smoke %s: base %s fair %s recompute %s -> %s\n", "'"$T"'", b, f, r, ok?"pass":"FAIL" > "/dev/stderr"; exit !ok}' \
    || { echo "smoke gate failed" >&2; exit 1; }
  A=$(remote "sbatch $SB --job-name=t406_e1 --array=1-$((N - 1))%12 --output=$O/logs/%x_%A_%a.out --wrap='$RUN'")
  printf 'array\t%s\n' "$A" >> JOBS.txt
  echo "PENDING $A"; exit 0
fi

# 3. pull
if [ ! -s corrfix_rows.tsv ]; then
  A=$(jobline array)
  n=$(remote "ls $O/rows/ | grep -v check | grep -c '\.tsv$'" || true)
  if [ "${n:-0}" -lt "$N" ]; then
    s="$(states "$A")"
    if live "$s"; then echo "PENDING $A ($n of $N rows)"; exit 0; fi
    echo "array $A ended with $n of $N row files: $s" >&2; exit 1
  fi
  remote "cd $O/rows && awk 'FNR>1||NR==1' \$(ls *.tsv | grep -v check) && true" > corrfix_rows.tsv
  remote "cd $O/rows && awk 'FNR>1||NR==1' *.check.tsv" > corrfix_checks.tsv
  if [ -z "$(jobline cost_cpu_h)" ]; then
    C=$(remote "sacct -S 2026-12-10 -j $(jobline smoke),$A -X -n -P -o ElapsedRaw,AllocCPUS" \
        | awk -F'|' '{s+=$1*$2} END{printf "%.2f", s/3600}')
    printf 'cost_cpu_h\t%s\n' "$C" >> JOBS.txt
  fi
fi
[ -s arm_verdicts.tsv ] || "$PY" -m tools.t406.corrfix collect --rows corrfix_rows.tsv \
  --checks corrfix_checks.tsv --fair-table ../fair/fair_val_per_target.tsv \
  --proxy-table ../pefold_run/proxy_per_target.tsv --out .

# 4. manifest
hash() { shasum -a 256 "$1" | cut -d' ' -f1; }
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in $(ls *.tsv *.txt *.md runall.sh 2>/dev/null | grep -v '^MANIFEST.tsv$' | sort); do
      printf 'corrfix/%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(hash "$f")"
    done
  } > MANIFEST.tsv
fi
bad=0
while IFS=$'\t' read -r p b s w; do
  [ "$p" = path ] && continue
  f=${p#corrfix/}
  if [ "$w" = git ] && [ "$(hash "$f")" != "$s" ]; then echo "MISMATCH $p" >&2; bad=1; fi
done < MANIFEST.tsv
[ "$bad" = 0 ] || exit 1
echo "PULLED $(awk 'NR>1' corrfix_rows.tsv | wc -l | tr -d ' ') rows"
