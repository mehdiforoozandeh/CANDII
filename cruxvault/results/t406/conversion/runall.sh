#!/bin/bash
# t406 D4 conversion choices (tools/t406/conversion.py). No arguments:
#
#   bash runall.sh
#
# Steps:
#   1-2. JOBS.txt has no line for a cluster -> copy tools/t406 into this chunk's own code folder
#        $BASE/<cluster>/code (not tools/t406/deploy.sh: its rsync --delete into the shared
#        /scratch/mforooz/t406/code removes the other chunks' modules under their queued jobs),
#        and submit:
#          Fir:  one array task per scored validation track (`conversion run`; 16G, 5 CPUs, 1.5 h,
#                %12, fc10713/fc10715 excluded), then `conversion collect` (afterany)
#          Nibi: `conversion blind` (reads two existing board files; opens no truth)
#        and write the job ids to JOBS.txt.
#   3.   an output missing on a cluster and a job of that cluster not finished -> `PENDING <ids>`
#        last, exit 0. Missing and every job finished -> `FAILED`, exit 1.
#   4.   rsync the validation tables here; the blind tables only when ../GATE_WRITTEN exists.
#        `PULLED <n> files` last.
# Bulk outputs: /scratch/mforooz/t406/conversion/<cluster>/ (plan rule; per-track tables and logs).
# ssh exit 69 or 255 means the tunnel is down: run `hpc up <cluster>`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
BASE=/scratch/mforooz/t406/conversion
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py'
VAL_FILES=(variants_val.tsv variants_summary_val.tsv checks_val.tsv)
BLIND_FILES=(variants_blind.tsv variants_summary_blind.tsv)

r() {   # r <cluster> <command>: ssh, tunnel-down aware
  local rc=0
  ssh -o BatchMode=yes "$1" "$2" || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $1 exited $rc: the tunnel is down. Run 'hpc up $1', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}

submit() {   # submit <cluster>: copy code, sbatch; prints "<cluster> <what> <id>" lines
  local H=$1 O=$BASE/$1
  r "$H" "mkdir -p $O/logs $O/code/tools/t406"
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$O/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/cruxvault/results/t406/tracks.tsv" "$H:$O/tracks.tsv"
  local common="--parsable --account=def-maxwl --gres=none"
  if [ "$H" = fir ]; then
    awk -F'\t' '$1=="validation" && $11==1 {print $2}' "$REPO/cruxvault/results/t406/tracks.tsv" \
      > /tmp/t406_conversion_tracks.$$
    local n; n=$(wc -l < /tmp/t406_conversion_tracks.$$ | tr -d ' ')
    rsync -a -e 'ssh -o BatchMode=yes' /tmp/t406_conversion_tracks.$$ "$H:$O/tracks.txt"
    rm -f /tmp/t406_conversion_tracks.$$
    local run="$ENV; set -euo pipefail; cd $O/code; T=\$(sed -n \"\$((SLURM_ARRAY_TASK_ID + 1))p\" $O/tracks.txt); python -m tools.t406.conversion run --index $O/tracks.tsv --track \$T --out $O"
    local A C
    A=$(r "$H" "sbatch $common --job-name=t406_conv --array=0-$((n - 1))%12 --exclude=fc10713,fc10715 --cpus-per-task=5 --mem=16G --time=1:30:00 --output=$O/logs/%x_%A_%a.out --wrap='$run'")
    C=$(r "$H" "sbatch $common --job-name=t406_conv_collect --dependency=afterany:$A --exclude=fc10713,fc10715 --cpus-per-task=1 --mem=4G --time=0:20:00 --output=$O/logs/%x_%j.out --wrap='$ENV; cd $O/code; python -m tools.t406.conversion collect --index $O/tracks.tsv --out $O'")
    echo "fir run_array $A ($n tracks; logs $O/logs/t406_conv_${A}_<i>.out)"
    echo "fir collect $C"
  else
    local B
    B=$(r "$H" "sbatch $common --job-name=t406_conv_blind --cpus-per-task=1 --mem=4G --time=0:20:00 --output=$O/logs/%x_%j.out --wrap='$ENV; cd $O/code; python -m tools.t406.conversion blind --index $O/tracks.tsv --out $O'")
    echo "nibi blind $B"
  fi
}

# 1-2. deploy and submit
# Per cluster: submit only when JOBS.txt has no line for it (never resubmit).
for H in fir nibi; do
  if ! grep -q "^$H " JOBS.txt 2>/dev/null; then
    out=$(submit "$H")
    printf '%s\n' "$out" >> JOBS.txt
    echo "2 submit: $(echo $out)"
  fi
done

# 3. state
check() {   # check <cluster> <files...>: echo pending ids, or "" when every output exists
  local H=$1; shift
  local miss
  miss=$(r "$H" "cd $BASE/$H && for f in $*; do [ -s \$f ] || echo \$f; done")
  [ -z "$miss" ] && return 0
  local ids; ids=$(awk -v h="$H" '$1==h {print $3}' JOBS.txt | tr '\n' ',')
  local live
  live=$(r "$H" "sacct -X -n -P -o JobID,State -j ${ids%,}" | awk -F'|' '$2 ~ /PENDING|RUNNING|REQUEUED|CONFIGURING|COMPLETING|SUSPENDED/ {print $1}' | sed 's/_.*//' | sort -u | tr '\n' ' ')
  if [ -n "$live" ]; then echo "$live"; return 0; fi
  echo "FAILED $H: missing $(echo $miss) and no job of ${ids%,} is live; see $BASE/$H/logs" >&2
  exit 1
}
pf=$(check fir "${VAL_FILES[*]}")
pn=$(check nibi "${BLIND_FILES[*]}")
pend="$pf $pn"
if [ -n "${pend// /}" ]; then
  echo "PENDING $(echo $pend)"
  exit 0
fi

# 4. pull
n=0
for f in "${VAL_FILES[@]}"; do
  rsync -a -e 'ssh -o BatchMode=yes' "fir:$BASE/fir/$f" "$f"; n=$((n + 1))
done
if [ -e ../GATE_WRITTEN ]; then
  for f in "${BLIND_FILES[@]}"; do
    rsync -a -e 'ssh -o BatchMode=yes' "nibi:$BASE/nibi/$f" "$f"; n=$((n + 1))
  done
fi
echo "PULLED $n files"
