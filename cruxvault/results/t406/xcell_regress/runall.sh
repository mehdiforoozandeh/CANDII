#!/bin/bash
# t406 X1: ChromImpute-like cross-cell regression on the sparse set (tools/t406/xcell_regress.py).
#
#   bash runall.sh           status: NOT SUBMITTED / PENDING <ids> / PULLED <n> files
#   bash runall.sh submit    (the foreman, after R2 row X1 = pass and decision (v)) step 1, then,
#                            on a second call once the smoke COMPLETED, step 2
#
# Fir only (validation). Gated: no job is submitted without the `submit` argument. Steps:
#   0. deploy   tools/t406 and the sparse assignment to a frozen copy at $C (never deploy.sh)
#   1. smoke    no `smoke` line in JOBS.txt: task 0 on chr21 only (fit and prediction), into
#               $S/smoke; its sacct ElapsedRaw x NCPUS is the measured CPU-h per target
#   2. submit   no `predict` line and the smoke COMPLETED: array 0-42%12 (one task per sparse
#               target, three nested models per task), then a wrapper job (afterok on the array)
#               that runs the frozen `run_score.sh submit` (ROOT=$EROOT, BOARD=validation) once per
#               model into $EROOT/xcell_<model>_sparse. Never resubmits.
#   3. pending  a model board missing and a job live -> `PENDING <ids>`, exit 0
#   4. pull     the three boards and the sparse entry's board to a temp folder; `xcell_regress
#               summarize` writes xcell_summary.tsv and feature_gain.tsv here. `PULLED <n> files`.
# BACKEND=ridge (numpy). Set it to tree only after the PI's yes on decision (v): the job then
# installs scikit_learn from the Alliance wheelhouse into its temporary venv.
# ssh exit 69 or 255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
H=fir
BACKEND=ridge
S=/scratch/mforooz/t406/xcell_regress/fir
C=$S/code_frozen
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv
AVERAGE=/scratch/mforooz/onion/aux/eic_v1_3_average.h5
EROOT=/scratch/mforooz/t406/entry
SPARSE_ENTRY=$EROOT/val_t401_seed0_sparse
SCORER=/scratch/mforooz/t399/entry/code
COV=/scratch/mforooz/t399/entry/val_cov_ext.tsv
MODELS=(same_cell same_cell_average full)
NT=$(awk 'NR>1' ../sparse/assignment.tsv | wc -l | tr -d ' ')
FORM=(--account=def-maxwl --gres=none --cpus-per-task=8 --mem=32000M --exclude=fc10713,fc10715
      --output=$S/logs/%x_%A_%a.out)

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
njobs() { awk -F'\t' '!/^#/ && NF>=2' JOBS.txt | wc -l | tr -d ' '; }
states() { remote "sacct -j $1 -X -n -o State" </dev/null | tr -s ' \n' ' '; }
live() { case "$(states "$1")" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }

deploy() {
  remote "mkdir -p $C/code/tools/t406 $S/logs"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$C/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' ../sparse/assignment.tsv ../tracks.tsv "$H:$C/"
  local pipx=""
  [ "$BACKEND" = tree ] && pipx=" scikit_learn"
  # the job form: run_score.sh's ENV line (StdEnv/2023, python/3.11, scipy-stack, venv + h5py)
  remote "cat > $S/predict_job.sh" <<EOF
#!/bin/bash
# usage: sbatch ... predict_job.sh <out> [extra xcell_regress predict args]
set -euo pipefail
source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack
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
}

submit() {
  # 1. smoke
  if [ -z "$(jobline smoke)" ]; then
    deploy
    J=$(remote "sbatch --parsable --job-name=t406_xcell_smoke ${FORM[*]} --time=3:00:00 --array=0 \
      $S/predict_job.sh $S/smoke --chroms chr21 --sim-chrom chr21")
    J=${J%%;*}
    printf 'smoke\t%s\n' "$J" >> JOBS.txt
    echo "1 smoke: task 0 on chr21, job $J" >&2
    echo "PENDING $J"
    return 0
  fi
  SM=$(jobline smoke)
  # 2. submit
  if [ -z "$(jobline predict)" ]; then
    st=$(states "$SM")
    case "$st" in
      *COMPLETED*) ;;
      *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) echo "PENDING $SM"; return 0 ;;
      *) echo "smoke $SM finished ($st); see $S/logs" >&2; return 1 ;;
    esac
    echo "smoke CPU-h (chr21, one target): $(remote "sacct -j $SM -X -n -P -o ElapsedRaw,NCPUS" | \
      awk -F'|' '{s+=$1*$2} END{printf "%.2f", s/3600}')" >&2
    deploy
    TRACKS=$(awk -F'\t' 'NR>1{printf "%s ", $1}' ../sparse/assignment.tsv)
    remote "mkdir -p $EROOT && { test -e $EROOT/code || ln -s $SCORER $EROOT/code; }"
    {
      echo '#!/bin/bash'
      echo 'set -euo pipefail'
      for m in "${MODELS[@]}"; do
        echo "ROOT=$EROOT BOARD=validation bash $SCORER/tools/t399/run_score.sh submit $S/pred/$m $COV $EROOT/xcell_${m}_sparse $TRACKS"
      done
    } | remote "cat > $S/score_wrapper.sh"
    P=$(remote "sbatch --parsable --job-name=t406_xcell ${FORM[*]} --time=12:00:00 \
      --array=0-$((NT - 1))%12 $S/predict_job.sh $S")
    P=${P%%;*}
    printf 'predict\t%s\n' "$P" >> JOBS.txt
    W=$(remote "sbatch --parsable --account=def-maxwl --gres=none --job-name=t406_xcell_scorewrap \
      --dependency=afterok:$P --time=00:15:00 --cpus-per-task=1 --mem=2000M \
      --exclude=fc10713,fc10715 --output=$S/logs/%x_%j.out $S/score_wrapper.sh")
    W=${W%%;*}
    printf 'scorewrap\t%s\n' "$W" >> JOBS.txt
    echo "2 submit: array $P ($NT tasks, %12), score wrapper $W (afterok)" >&2
    echo "PENDING $P $W"
  fi
}

if [ "${1:-}" = submit ]; then
  submit
  exit $?
fi

if [ "$(njobs)" = 0 ]; then
  echo "NOT SUBMITTED (waiting on R2 and decision v)"
  exit 0
fi

# 3. pending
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
    echo "smoke $(jobline smoke) only; run 'bash runall.sh submit' after reading its CPU-h" >&2
  fi
  if [ -n "$ids" ]; then
    echo "PENDING $ids"
    exit 0
  fi
  echo "no live job and a model board missing; see $S/logs and $EROOT/xcell_*_sparse/logs" >&2
  exit 1
fi

# 4. pull and summarize
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
BOARDS=()
for m in "${MODELS[@]}"; do
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$EROOT/xcell_${m}_sparse/board_validation.tsv" "$T/$m.tsv"
  BOARDS+=(--board "$m=$T/$m.tsv")
done
rsync -a -e 'ssh -o BatchMode=yes' "$H:$SPARSE_ENTRY/board_validation.tsv" "$T/sparse.tsv"
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
PYTHONPATH="$REPO" "$PY" -m tools.t406.xcell_regress summarize --assignment ../sparse/assignment.tsv \
  --sparse-board "$T/sparse.tsv" --average-route ../baselines/average_route_val.tsv \
  "${BOARDS[@]}" --out . >&2
n=0
for f in xcell_summary.tsv feature_gain.tsv; do
  [ -s "$f" ] && n=$((n + 1))
done
echo "PULLED $n files"
