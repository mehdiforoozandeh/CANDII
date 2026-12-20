#!/bin/bash
# crux t407: sparse-input dropout arm (plan t406, chunk P1). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Fir only. Steps:
#   0. kit      when /scratch/mforooz/t406/P1/fir/kit_r1 is absent: `git archive` of the last commit
#               that touched tools/minicandi or slurm/t406/submit_dropout.sh, unpacked there (a
#               frozen per-chunk copy; never deploy.sh, never push_kit.sh), wheels -> the shared
#               /project/def-maxwl/mforooz/onion_kit/wheels, the sha in .kit_stamp
#   1. submit   when JOBS.txt has no `train` line: slurm/t406/submit_dropout.sh on Fir (train, then the
#               sparse-set prediction afterok, then the validation scoring afterok); ids -> JOBS.txt
#   2. pending  the board missing and a job live -> `PENDING <ids>`, exit 0
#   3. pull     board_validation.tsv of entry sparse_dropout_seed0_sparse_v131 here; `PULLED <n> files`
#               Steps 0-3 run only while board_validation.tsv is missing, so a finished folder
#               reruns as a check and never reaches the cluster.
#   4. baseline the S1 sparse entry's board and decomposition, and the r_mu_obs index and job
#               script of the dropout arm -> rsync from Fir (paths at BASE_* below)
#   5. compare  compare_vs_sparse.tsv missing -> compare_vs_sparse.py, arm decomposition skipped
#               ("-"), so the table carries gwcorr and gwspear only
#   6. manifest MANIFEST.tsv missing -> hash every output
#   7. check    always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# Hand-written records (JOBS.txt, compare_vs_sparse.py) are not outputs; the script never writes
# compare_vs_sparse.py and only appends job ids to JOBS.txt in step 1.
# Retry 1 (2026-12-08): attempt 0 (JOBS.txt lines *_a0, kit .../fir/kit) failed in training on the
# eic_v1_3 Average; its lines stay as the record. Retry 1 uses kit_r1, tables eic_v1_3_1 and the
# eic_v1_3_1 Average (submit_dropout.sh); its lines are train, predict, scorewrap, kit.
# Retry 2 (2026-12-08): predict 9110898 failed (eval set on eic_v1_3 tables, run on eic_v1_3_1).
# slurm/t406/resubmit_dropout_predict.sh predicted and scored the same run on the eic_v1_3_1
# sparse set /scratch/mforooz/t406/sparse_v131/evalset_sparse.json; lines predict_r2, scorewrap_r2;
# entry sparse_dropout_seed0_sparse_v131 (steps 2 and 3 read it).
# Outputs on Fir: /scratch/mforooz/t406/retrain_dropout/ (runs/, val_pred/, logs/), the entry under
# /scratch/mforooz/t406/entry/sparse_dropout_seed0_sparse_v131. ssh exit 69 or 255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../.. && pwd)
H=fir
KIT=/scratch/mforooz/t406/P1/fir/kit_r1
WHEELS=/project/def-maxwl/mforooz/onion_kit/wheels
ENTRY=/scratch/mforooz/t406/entry/sparse_dropout_seed0_sparse_v131
BASE_BOARD=/scratch/mforooz/t406/entry/val_t401_seed0_sparse/board_validation.tsv
BASE_DECOMP=/scratch/mforooz/t406/sparse_diag/fir/decomposition/decomposition_val.tsv
RMUOBS=/scratch/mforooz/t406/arm_rmuobs/dropout/index.tsv
RMUOBS_JOB=/scratch/mforooz/t406/arm_rmuobs/job.sh
PY=/Users/mforooz/miniforge3/envs/candii/bin/python
OUTS=(board_validation.tsv baseline_board_validation_sparse.tsv
      baseline_decomposition_val_sparse.tsv rmuobs_index.tsv rmuobs_job.sh
      compare_vs_sparse.tsv)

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

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

pull() {  # pull <remote abs path> <local path>
  [ -s "$2" ] && return 0
  local rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$1" "$2" || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $H:$1 failed" >&2; exit 1; }
  echo "pulled $2"
}

# steps 0-3: only while the arm's own board is missing
if [ -s board_validation.tsv ]; then
  echo "0-3 entry: have board_validation.tsv"
else

# 0. kit
SHA=$(git -C "$REPO" log -1 --format=%H -- tools/minicandi slurm/t406/submit_dropout.sh)
if ! remote "test -s $KIT/.kit_stamp"; then
  remote "mkdir -p $KIT"
  git -C "$REPO" archive --format=tar "$SHA" -- . ':!cruxvault' \
    | ssh -o BatchMode=yes "$H" "tar -x -C $KIT"
  remote "cd $KIT && ln -sfn $WHEELS wheels && printf 'kit=t407-P1 git=%s pushed=%s\n' $SHA \
    \$(date -u +%Y-%m-%dT%H:%M:%SZ) > .kit_stamp"
  echo "0 kit: $KIT at $SHA" >&2
fi
have=$(remote "sed -n 's/.*git=\([0-9a-f]*\).*/\1/p' $KIT/.kit_stamp")
[ "$have" = "$SHA" ] || echo "note: kit is at $have, the branch code at $SHA (kit stays frozen)" >&2

# 1. submit
if [ -z "$(jobline train)" ]; then
  out=$(remote "bash $KIT/slurm/t406/submit_dropout.sh $KIT")
  printf '%s\n' "$out" | awk 'NF==2{printf "%s\t%s\n", $1, $2}' >> JOBS.txt
  printf 'kit\t%s\n' "$have" >> JOBS.txt
  echo "1 submit: $(tr '\n\t' '  ' <<< "$out")" >&2
fi

# 2. pending
if ! remote "test -s $ENTRY/board_validation.tsv"; then
  ids="$(jobline train) $(jobline predict_r2) $(jobline scorewrap_r2)"
  if remote "test -s $ENTRY/JOBS.txt"; then   # score + collect jobs the wrapper submitted
    ids+=" $(remote "awk '{print \$2}' $ENTRY/JOBS.txt" | tr '\n' ' ')"
  fi
  live=""
  for j in $ids; do
    case "$(states "$j")" in
      *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) live+="${live:+ }$j" ;;
    esac
  done
  if [ -n "$live" ]; then
    echo "PENDING $live"
    exit 0
  fi
  echo "no live job and no $ENTRY/board_validation.tsv; see /scratch/mforooz/t406/retrain_dropout/logs" >&2
  exit 1
fi

# 3. pull
rsync -a -e 'ssh -o BatchMode=yes' "$H:$ENTRY/board_validation.tsv" board_validation.tsv
echo "PULLED 1 files"
fi

# 4. baseline
pull "$BASE_BOARD" baseline_board_validation_sparse.tsv
pull "$BASE_DECOMP" baseline_decomposition_val_sparse.tsv
pull "$RMUOBS" rmuobs_index.tsv
pull "$RMUOBS_JOB" rmuobs_job.sh
echo "4 baseline: 4 outputs present"

# 5. compare
if [ ! -s compare_vs_sparse.tsv ]; then
  "$PY" compare_vs_sparse.py sparse_dropout board_validation.tsv - \
    baseline_board_validation_sparse.tsv baseline_decomposition_val_sparse.tsv \
    compare_vs_sparse.tsv > /dev/null
  echo "5 compare: wrote compare_vs_sparse.tsv"
fi

# 6. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "6 manifest: wrote MANIFEST.tsv"
fi

# 7. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "7 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
