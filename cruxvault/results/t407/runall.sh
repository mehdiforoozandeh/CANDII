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
