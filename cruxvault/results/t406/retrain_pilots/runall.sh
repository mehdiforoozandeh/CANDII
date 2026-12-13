#!/bin/bash
# t406 F4: two config-only retrain arms of the t401 model (plan chunk F4), seed 0, Fir CPU:
#   long       windows_seen 640000 (4 x the base budget)
#   bin_equal  loss_bin_equal true
# Configs: tools/minicandi/configs/t406/; base tools/minicandi/configs/recipe/t401/combo_w2x_ext.json
# at origin/implementation/t401-retrain-extended-counts (4f69cf35).
#
#   bash runall.sh
#
# No arguments, no environment variables. Steps:
#   1. submit   only when JOBS.txt is absent: copy the two configs, slurm/t406/submit_pilots.sh and
#               ../sparse/assignment.tsv into the frozen copy $C (never deploy.sh), run
#               submit_pilots.sh there (train -> progress check, train -> sparse prediction ->
#               scoring per arm), and write JOBS.txt. Never resubmits.
#   2. pending  an arm's board missing and a job live -> `PENDING <ids>`, exit 0
#   3. ready    both boards exist -> `READY <n> boards` with their paths on stderr. The arm-vs-
#               sparse-entry table (pilot_summary.tsv) is not built here.
# Outputs: runs under /scratch/mforooz/t406/retrain_pilots/runs/<arm>/seed0, predictions under
# .../val_pred/<arm>_seed0_sparse, entries /scratch/mforooz/t406/entry/<arm>_seed0_sparse.
# ssh exit 69 or 255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
H=fir
C=/scratch/mforooz/t406/F4/fir
EROOT=/scratch/mforooz/t406/entry
ARMS=(long bin_equal)

remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2
    exit "$rc"
  fi
  return "$rc"
}
states() { remote "sacct -j $1 -X -n -o State" </dev/null | tr -s ' \n' ' '; }

# 1. submit
if [ ! -f JOBS.txt ]; then
  remote "mkdir -p $C/configs"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO"/tools/minicandi/configs/t406/combo_w2x_ext_{long,bin_equal}.json "$H:$C/configs/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/submit_pilots.sh" ../sparse/assignment.tsv "$H:$C/"
  out=$(remote "bash $C/submit_pilots.sh")
  grep -qE '^train_long	[0-9]+$' <<< "$out" || { echo "submit failed: $out" >&2; exit 1; }
  grep -E '^[a-z_]+	[0-9]+$' <<< "$out" > JOBS.txt
  echo "1 submit: $(wc -l < JOBS.txt | tr -d ' ') jobs" >&2
fi

# 2. pending / 3. ready
ready=0
live=""
for a in "${ARMS[@]}"; do
  if remote "test -s $EROOT/${a}_seed0_sparse/board_validation.tsv"; then
    ready=$((ready + 1))
    echo "$EROOT/${a}_seed0_sparse/board_validation.tsv" >&2
    continue
  fi
  ids=$(awk -F'\t' -v a="$a" '$1 ~ "_"a"$" && $1 !~ /^progress/ {print $2}' JOBS.txt)
  if remote "test -s $EROOT/${a}_seed0_sparse/JOBS.txt"; then   # score + collect jobs
    ids+=" $(remote "awk '{print \$2}' $EROOT/${a}_seed0_sparse/JOBS.txt" | tr '\n' ' ')"
  fi
  for j in $ids; do
    case "$(states "$j")" in
      *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) live+="${live:+ }$j" ;;
    esac
  done
done
if [ "$ready" = "${#ARMS[@]}" ]; then
  echo "READY $ready boards"
elif [ -n "$live" ]; then
  echo "PENDING $live"
else
  echo "no live job and $ready of ${#ARMS[@]} boards; see $C/logs and /scratch/mforooz/t406/retrain_pilots/logs" >&2
  exit 1
fi
