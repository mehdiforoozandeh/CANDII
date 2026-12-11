#!/bin/bash
# t406 X1: ChromImpute-like cross-cell regression on the sparse set (tools/t406/xcell_regress.py).
#
#   bash runall.sh                status: NOT SUBMITTED / PENDING <ids> / PULLED <n> files
#   bash runall.sh submit         (the foreman) 1. smoke, or, once the smoke COMPLETED,
#                                 2. the estimate: prints smoke_cpuh_chr21, est_cpuh_per_target,
#                                 est_total and stops
#   bash runall.sh submit array   3. the array and the score wrapper (after reading the estimate)
#
# Gate: every `submit` exits non-zero unless ../DIAGNOSIS_SPARSE.md has a `| X1 ` row whose
# verdict (last cell) is `pass` (R2). BACKEND=tree needs the PI's yes on decision (v).
# Fir only (validation). Steps:
#   1. smoke    no `smoke` line in JOBS.txt: deploy tools/t406 ONCE to a frozen copy $C (refused
#               if $C/SHA exists or tools/t406 has uncommitted changes); `code <tree sha>` goes to
#               JOBS.txt and $C/SHA. Then task 0 on chr21 only (fit and prediction) into $S/smoke.
#   2. estimate smoke COMPLETED: smoke_cpuh_chr21 = sacct ElapsedRaw x NCPUS / 3600; the target
#               row's sim_seconds (the similarity ranking, fixed cost) gives sim_cpuh;
#               est_cpuh_per_target = (smoke - sim) x TOTAL_BINS / CHR21_BINS + sim;
#               est_total = NT x est_cpuh_per_target (prediction only; scoring adds about 45).
#   3. array    refused when est_total > 600 or when the local tools/t406 tree differs from
#               $C/SHA. Array 0-(NT-1)%12, --time = 2 x the estimated wall time (8 CPUs), at
#               least 1 h, at most 24 h; then a wrapper job (afterok) runs the frozen
#               `run_score.sh submit` (ROOT=$EROOT, BOARD=validation) once per model into
#               $EROOT/xcell_<model>_sparse. Never resubmits; never redeploys.
#   4. pending  a model board missing and a job live -> `PENDING <ids>`, exit 0
#   5. pull     all boards present: `xcell_regress summarize` runs on Fir into $S (once), then
#               xcell_summary.tsv, feature_gain.tsv and gate_x2.txt are pulled here. `PULLED <n> files`.
# ssh exit 69 or 255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
H=fir
BACKEND=${BACKEND:-ridge}
S=/scratch/mforooz/t406/xcell_regress/fir
C=$S/code_frozen
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv
AVERAGE=/scratch/mforooz/onion/aux/eic_v1_3_average.h5
EROOT=/scratch/mforooz/t406/entry
SPARSE_ENTRY=$EROOT/val_t401_seed0_sparse
SCORER=/scratch/mforooz/t399/entry/code
COV=/scratch/mforooz/t399/entry/val_cov_ext.tsv
MODELS=(same_cell same_cell_average full)
TOTAL_BINS=121241684     # chr1-22, chrX on the Average grid (Fir eic_v1_3_average.h5, read 2026-12-07)
CHR21_BINS=1868399
CAP=600
CPUS=8
NT=$(awk 'NR>1' ../sparse/assignment.tsv | wc -l | tr -d ' ')
FORM=(--account=def-maxwl --gres=none --cpus-per-task=$CPUS --mem=32000M --exclude=fc10713,fc10715
      --output=$S/logs/%x_%A_%a.out)
ENVL='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack'

remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2
    exit "$rc"
  fi
  return "$rc"
}
jobline() { awk -F'\t' -v k="$1" '!/^#/ && $1==k{print $2}' JOBS.txt | tail -1; }
states() { remote "sacct -j $1 -X -n -o State" </dev/null | tr -s ' \n' ' '; }
live() { case "$(states "$1")" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }
tree_sha() { git -C "$REPO" rev-parse HEAD:tools/t406; }

gate() {
  local f=../DIAGNOSIS_SPARSE.md v=""
  [ -f "$f" ] && v=$(awk -F'|' '/^\| X1 /{x=$(NF-1); gsub(/[ `*]/, "", x); print x}' "$f" | tail -1)
  if [ "$v" != pass ]; then
    echo "gate: no '| X1 ' row with verdict pass in $f (got '${v:-none}'); nothing submitted" >&2
    exit 2
  fi
}

check_sha() {
  local want got
  want=$(jobline code)
  got=$(tree_sha)
  if [ -z "$want" ] || [ "$got" != "$want" ] || ! git -C "$REPO" diff --quiet HEAD -- tools/t406; then
    echo "tools/t406 is $got (or dirty); the smoke ran on ${want:-?}. Refused." >&2
    exit 1
  fi
  [ "$(remote "cat $C/SHA")" = "$want" ] || { echo "$C/SHA != $want. Refused." >&2; exit 1; }
}

deploy_once() {
  git -C "$REPO" diff --quiet HEAD -- tools/t406 || { echo "tools/t406 has uncommitted changes" >&2; exit 1; }
  if remote "test -e $C/SHA"; then echo "$C/SHA exists: already deployed; refused" >&2; exit 1; fi
  local sha pipx=""
  sha=$(tree_sha)
  [ "$BACKEND" = tree ] && pipx=" scikit_learn==1.8.0"
  remote "mkdir -p $C/code/tools/t406 $S/logs"
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$C/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' ../sparse/assignment.tsv ../tracks.tsv \
    ../baselines/average_route_val.tsv "$H:$C/"
  # the job form: run_score.sh's ENV line (StdEnv/2023, python/3.11, scipy-stack, venv + h5py)
  remote "cat > $S/predict_job.sh" <<EOF
#!/bin/bash
# usage: sbatch ... predict_job.sh <out> [extra xcell_regress predict args]; backend $BACKEND
set -euo pipefail
$ENVL
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=\${SLURM_CPUS_PER_TASK:-1}
virtualenv -q --no-download --system-site-packages \$SLURM_TMPDIR/venv
source \$SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py$pipx
OUT=\$1; shift
cd $C/code
python -m tools.t406.xcell_regress predict --task \${SLURM_ARRAY_TASK_ID:-0} \
  --assignment $C/assignment.tsv --index $C/tracks.tsv --tables $TABLES --average $AVERAGE \
  --backend $BACKEND --out \$OUT "\$@"
EOF
  remote "echo $sha > $C/SHA"
  printf 'code\t%s\n' "$sha" >> JOBS.txt
}

estimate() {  # prints "smoke_cpuh_chr21 sim_cpuh est_cpuh_per_target est_total wall_h"
  local sm=$1 cpuh sims
  cpuh=$(remote "sacct -j $sm -X -n -P -o ElapsedRaw,NCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.4f", s/3600}')
  sims=$(remote "awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[\$i]=i; next} \$h[\"role\"]==\"target\"{print \$h[\"sim_seconds\"]}' $S/smoke/rows/fit_*.tsv")
  awk -v c="$cpuh" -v s="${sims:-0}" -v n="$NT" -v tb=$TOTAL_BINS -v cb=$CHR21_BINS -v k=$CPUS 'BEGIN{
    sim = s * k / 3600; if (sim > c) sim = c
    per = (c - sim) * tb / cb + sim
    printf "%.3f %.3f %.3f %.1f %.2f\n", c, sim, per, n * per, per / k }'
}

submit() {
  gate
  # 1. smoke
  if [ -z "$(jobline smoke)" ]; then
    deploy_once
    J=$(remote "sbatch --parsable --job-name=t406_xcell_smoke ${FORM[*]} --time=3:00:00 --array=0 \
      $S/predict_job.sh $S/smoke --chroms chr21 --sim-chrom chr21")
    J=${J%%;*}
    printf 'smoke\t%s\n' "$J" >> JOBS.txt
    echo "1 smoke: task 0 on chr21, job $J" >&2
    echo "PENDING $J"
    return 0
  fi
  SM=$(jobline smoke)
  if [ -n "$(jobline predict)" ]; then echo "array $(jobline predict) already submitted" >&2; return 0; fi
  st=$(states "$SM")
  case "$st" in
    *COMPLETED*) ;;
    *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) echo "PENDING $SM"; return 0 ;;
    *) echo "smoke $SM finished ($st); see $S/logs" >&2; return 1 ;;
  esac
  check_sha
  read -r SMOKE SIM PER TOTAL WALL <<< "$(estimate "$SM")"
  echo "smoke_cpuh_chr21 $SMOKE"
  echo "est_cpuh_per_target $PER (similarity $SIM, not scaled)"
  echo "est_total $TOTAL (for $NT targets; scoring adds about 45; cap $CAP)"
  # 2. estimate only, unless `submit array`
  if [ "${1:-}" != array ]; then
    echo "estimate only; run 'bash runall.sh submit array' to submit the array" >&2
    return 0
  fi
  # 3. array
  if awk -v t="$TOTAL" -v c=$CAP 'BEGIN{exit !(t > c)}'; then
    echo "est_total $TOTAL CPU-h > $CAP: refused" >&2
    return 1
  fi
  HRS=$(awk -v w="$WALL" 'BEGIN{h = int(2 * w) + 1; if (h > 24) h = 24; print h}')
  TRACKS=$(awk -F'\t' 'NR>1{printf "%s ", $1}' ../sparse/assignment.tsv)
  remote "mkdir -p $EROOT && { test -e $EROOT/code || ln -s $SCORER $EROOT/code; }"
  {
    echo '#!/bin/bash'
    echo 'set -euo pipefail'
    for m in "${MODELS[@]}"; do
      echo "ROOT=$EROOT BOARD=validation bash $SCORER/tools/t399/run_score.sh submit $S/pred/$m $COV $EROOT/xcell_${m}_sparse $TRACKS"
    done
  } | remote "cat > $S/score_wrapper.sh"
  P=$(remote "sbatch --parsable --job-name=t406_xcell ${FORM[*]} --time=$HRS:00:00 \
    --array=0-$((NT - 1))%12 $S/predict_job.sh $S")
  P=${P%%;*}
  printf 'predict\t%s\n' "$P" >> JOBS.txt
  W=$(remote "sbatch --parsable --account=def-maxwl --gres=none --job-name=t406_xcell_scorewrap \
    --dependency=afterok:$P --time=00:15:00 --cpus-per-task=1 --mem=2000M \
    --exclude=fc10713,fc10715 --output=$S/logs/%x_%j.out $S/score_wrapper.sh")
  W=${W%%;*}
  printf 'scorewrap\t%s\n' "$W" >> JOBS.txt
  echo "3 array: $P ($NT tasks, %12, --time $HRS h), score wrapper $W (afterok)" >&2
  echo "PENDING $P $W"
}

if [ "${1:-}" = submit ]; then
  submit "${2:-}"
  exit $?
fi

if [ -z "$(jobline smoke)" ]; then
  echo "NOT SUBMITTED (waiting on R2 and decision v)"
  exit 0
fi

# 4. pending
missing=0
for m in "${MODELS[@]}"; do
  remote "test -s $EROOT/xcell_${m}_sparse/board_validation.tsv" || missing=1
done
if [ "$missing" = 1 ]; then
  ids=""
  for j in $(jobline smoke) $(jobline predict) $(jobline scorewrap); do
    live "$j" && ids+="${ids:+ }$j"
  done
  for m in "${MODELS[@]}"; do   # score + collect jobs the wrapper submitted
    E=$EROOT/xcell_${m}_sparse
    if remote "test -s $E/JOBS.txt"; then
      for j in $(remote "awk '{print \$2}' $E/JOBS.txt"); do live "$j" && ids+="${ids:+ }$j"; done
    fi
  done
  if [ -z "$(jobline predict)" ]; then
    echo "smoke $(jobline smoke) only; run 'bash runall.sh submit' for the estimate" >&2
  fi
  if [ -n "$ids" ]; then
    echo "PENDING $ids"
    exit 0
  fi
  echo "no live job and a model board missing; see $S/logs and $EROOT/xcell_*_sparse/logs" >&2
  exit 1
fi

# 5. summarize on Fir (once), then pull
if ! remote "test -s $S/xcell_summary.tsv && test -s $S/feature_gain.tsv && test -s $S/gate_x2.txt"; then
  B=""
  for m in "${MODELS[@]}"; do B+=" --board $m=$EROOT/xcell_${m}_sparse/board_validation.tsv"; done
  remote "$ENVL; cd $C/code && python -m tools.t406.xcell_regress summarize \
    --assignment $C/assignment.tsv --sparse-board $SPARSE_ENTRY/board_validation.tsv \
    --average-route $C/average_route_val.tsv $B --out $S" >&2
fi
n=0
for f in xcell_summary.tsv feature_gain.tsv gate_x2.txt; do
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$S/$f" "./$f"
  [ -s "$f" ] && n=$((n + 1))
done
echo "PULLED $n files"
