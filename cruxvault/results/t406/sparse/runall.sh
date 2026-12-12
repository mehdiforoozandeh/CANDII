#!/bin/bash
# t406 S1: the sparse-input validation set (tools/t406/sparse_set.py; rule in THINNING_RULE.md).
# Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Fir only (validation); the blind profile was built once on
# Nibi from input lists (THINNING_RULE.md, "Build") and is committed here. Steps:
#   0. build    thinned eval set /scratch/mforooz/t406/sparse/evalset_sparse.json when absent, from a
#               frozen code copy at $C/code (never deploy.sh); its sha256 must equal THINNING_RULE.md's
#   1. smoke    no `smoke` line in JOBS.txt: array task 1 (cell C03, one target, slot (1,0)) of the
#               D5 prediction form with `--chroms chr21` (the kit's cost probe), into the real output
#               folder (predict.py resumes finished chromosomes)
#   2. submit   no `predict` line and the smoke COMPLETED: the D5 form (--array=0-24%12, 20 h,
#               8 CPUs, 32000M, bad nodes excluded), then a wrapper job (afterok on the array) that
#               runs the frozen `run_score.sh submit` (ROOT=/scratch/mforooz/t406/entry,
#               BOARD=validation, entry val_t401_seed0_sparse) over the 43 tracks. Never resubmits.
#   3. pending  the sparse board missing and a job live -> `PENDING <ids>`, exit 0
#   4. pull     both boards (dense val_t401_seed0 and sparse) to a temp folder, then
#               `sparse_set compare` writes sparse_vs_dense_val.tsv, sparse_summary_val.tsv and
#               tracks_sparse.tsv here. Last line `PULLED <n> files`.
# Outputs: /scratch/mforooz/t406/sparse/ (prediction under val_pred/), the entry under
# /scratch/mforooz/t406/entry/val_t401_seed0_sparse. ssh exit 69 or 255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
H=fir
S=/scratch/mforooz/t406/sparse
C=/scratch/mforooz/t406/S1/fir
KIT=/project/def-maxwl/mforooz/onion_kit/T399
RUN=/project/def-maxwl/mforooz/ONION/runs_t401/rcp_combo_w2x_unet_ext/seed0
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
DENSE_EV=/project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json
EV=$S/evalset_sparse.json
PRED=$S/val_pred/t401_seed0_sparse
EROOT=/scratch/mforooz/t406/entry
ENTRY=$EROOT/val_t401_seed0_sparse
DENSE_ENTRY=/scratch/mforooz/t399/entry/val_t401_seed0
SCORER=/scratch/mforooz/t399/entry/code
COV=/scratch/mforooz/t399/entry/val_cov_ext.tsv
SHA=$(grep -o '`[0-9a-f]\{64\}`' THINNING_RULE.md | tr -d '`')
FORM=(--account=def-maxwl --time=20:00:00 --cpus-per-task=8 --mem=32000M --gres=none
      --exclude=fc10713,fc10715 --output=$S/logs/%x_%A_%a.out)
ARGS=("$KIT/slurm/minicandi/predict.sh" "$KIT" "$RUN" "$TABLES" "$EV" val "$PRED" cpu
      --fraglen-table /project/def-maxwl/mforooz/ONION/e2/eic_v1_fraglen.tsv)

remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2
    exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
states() { remote "sacct -j $1 -X -n -o State" </dev/null | tr -s ' \n' ' '; }

# 0. build
if ! remote "test -s $EV"; then
  remote "mkdir -p $C/code/tools/t406 $S/logs"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$C/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' ../tracks.tsv "$H:$C/tracks.tsv"
  rsync -a -e 'ssh -o BatchMode=yes' blind_profile.tsv "$H:$S/blind_profile.tsv"
  remote "cd $C/code && python3 -m tools.t406.sparse_set build --evalset $DENSE_EV --tables $TABLES \
    --index $C/tracks.tsv --blind-profile $S/blind_profile.tsv --out $C/build --evalset-out $EV" >&2
fi
got=$(remote "sha256sum $EV" | cut -d' ' -f1)
[ "$got" = "$SHA" ] || { echo "$EV sha256 $got != THINNING_RULE.md $SHA" >&2; exit 1; }

# 1. smoke
if [ -z "$(jobline smoke)" ]; then
  remote "mkdir -p $S/logs"
  J=$(remote "sbatch --parsable --job-name=t406_sparse_smoke ${FORM[*]} --array=1 ${ARGS[*]} --chroms chr21")
  J=${J%%;*}
  printf 'smoke\t%s\n' "$J" >> JOBS.txt
  echo "1 smoke: array task 1 (C03M02, chr21), job $J" >&2
fi
SM=$(jobline smoke)

# 2. submit
if [ -z "$(jobline predict)" ]; then
  st=$(states "$SM")
  case "$st" in
    *COMPLETED*) ;;
    *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) echo "PENDING $SM"; exit 0 ;;
    *) echo "smoke $SM finished ($st); see $S/logs" >&2; exit 1 ;;
  esac
  TRACKS=$(awk -F'\t' 'NR>1{printf "%s ", $1}' assignment.tsv)
  remote "mkdir -p $EROOT && { test -e $EROOT/code || ln -s $SCORER $EROOT/code; }"
  remote "cat > $S/score_wrapper.sh" <<EOF
#!/bin/bash
set -euo pipefail
test -f $PRED/DONE
ROOT=$EROOT BOARD=validation bash $SCORER/tools/t399/run_score.sh submit $PRED $COV $ENTRY $TRACKS
EOF
  P=$(remote "sbatch --parsable --job-name=t406_sparse ${FORM[*]} --array=0-24%12 ${ARGS[*]}")
  P=${P%%;*}
  printf 'predict\t%s\n' "$P" >> JOBS.txt
  W=$(remote "sbatch --parsable --account=def-maxwl --gres=none --job-name=t406_sparse_scorewrap \
    --dependency=afterok:$P --time=00:15:00 --cpus-per-task=1 --mem=2000M \
    --exclude=fc10713,fc10715 --output=$S/logs/%x_%j.out $S/score_wrapper.sh")
  W=${W%%;*}
  printf 'scorewrap\t%s\n' "$W" >> JOBS.txt
  echo "2 submit: prediction array $P (25 tasks, %12), score wrapper $W (afterok)" >&2
fi

# 3. pending
if ! remote "test -s $ENTRY/board_validation.tsv"; then
  ids="$(jobline predict) $(jobline scorewrap)"
  live=""
  for j in $ids; do
    case "$(states "$j")" in
      *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) live+="${live:+ }$j" ;;
    esac
  done
  if remote "test -s $ENTRY/JOBS.txt"; then   # score + collect jobs the wrapper submitted
    for j in $(remote "awk '{print \$2}' $ENTRY/JOBS.txt"); do
      case "$(states "$j")" in
        *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) live+="${live:+ }$j" ;;
      esac
    done
  fi
  if [ -n "$live" ]; then
    echo "PENDING $live"
    exit 0
  fi
  echo "no live job and no $ENTRY/board_validation.tsv; see $S/logs and $ENTRY/logs" >&2
  exit 1
fi

# 4. pull and compare
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
rsync -a -e 'ssh -o BatchMode=yes' "$H:$DENSE_ENTRY/board_validation.tsv" "$T/dense.tsv"
rsync -a -e 'ssh -o BatchMode=yes' "$H:$ENTRY/board_validation.tsv" "$T/sparse.tsv"
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
PYTHONPATH="$REPO" "$PY" -m tools.t406.sparse_set compare --assignment assignment.tsv \
  --index ../tracks.tsv --dense-board "$T/dense.tsv" --sparse-board "$T/sparse.tsv" --out . >&2
n=0
for f in sparse_vs_dense_val.tsv sparse_summary_val.tsv tracks_sparse.tsv; do
  [ -s "$f" ] && n=$((n + 1))
done
echo "PULLED $n files"
