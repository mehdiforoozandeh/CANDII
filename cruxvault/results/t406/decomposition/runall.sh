#!/bin/bash
# t406 D1 decomposition: where genome-wide correlation is lost (count prediction, conversion, or
# the truth's distance from our reads), plus the alignment (lag), chromosome and window-edge checks.
#
#   bash runall.sh
#
# No arguments. Steps (blind board on Nibi, validation board on Fir):
#   1. deploy  copy tools/t406/{__init__,common,decomposition}.py and tracks.tsv to the chunk's own
#              /scratch/mforooz/t406/decomposition/code on both clusters. (Not tools/t406/deploy.sh:
#              its rsync --delete into the shared code dir would remove sibling chunks' modules
#              under their queued jobs.)
#   2. submit  JOBS.txt absent -> one array (a task per scored track: python -m
#              tools.t406.decomposition track) plus one collect job (afterany) per cluster; the ids
#              go to JOBS.txt. A present JOBS.txt is never resubmitted.
#   3. pending a wanted table is missing on the cluster and a job of that cluster is still in
#              squeue -> print `PENDING <ids>` last and exit 0.
#   4. pull    rsync the validation tables; the blind tables only when ../GATE_WRITTEN exists (R1
#              writes it after it commits the gate table). Print `PULLED <n> files` last.
# Cluster outputs: /scratch/mforooz/t406/decomposition/<cluster>/ (parts/<track>.json, logs/, the
# tables). ssh exit 69 or 255 means the tunnel is down: run `hpc up <cluster>`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
T=/scratch/mforooz/t406/decomposition
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py'
TABLES=(decomposition decomposition_by_assay decomposition_by_inputs lag_scan per_chrom window_edge)

remote() {   # remote <host> <command>
  local rc=0
  ssh -o BatchMode=yes "$1" "$2" || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $1 exited $rc: the tunnel is down. Run 'hpc up $1', then rerun." >&2
    exit "$rc"
  fi
  return "$rc"
}
board_of() { [ "$1" = nibi ] && echo blind || echo validation; }
sfx_of()   { [ "$1" = nibi ] && echo blind || echo val; }

# 1. deploy (only before a submission; queued jobs read this copy)
if [ ! -s JOBS.txt ]; then
  for H in nibi fir; do
    remote "$H" "mkdir -p $T/code/tools/t406 $T/$H/logs" >/dev/null
    rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/__init__.py" "$REPO/tools/t406/common.py" \
      "$REPO/tools/t406/decomposition.py" "$H:$T/code/tools/t406/" \
      || { echo "rsync to $H failed" >&2; exit 1; }
    rsync -a -e 'ssh -o BatchMode=yes' "$REPO/cruxvault/results/t406/tracks.tsv" "$H:$T/code/" \
      || { echo "rsync to $H failed" >&2; exit 1; }
  done
  echo "1 deploy: code -> nibi,fir:$T/code"
fi

# 2. submit
if [ ! -s JOBS.txt ]; then
  : > JOBS.txt.tmp
  for H in nibi fir; do
    B=$(board_of "$H")
    n=$(awk -F'\t' -v b="$B" 'NR>1 && $1==b && $11==1' "$REPO/cruxvault/results/t406/tracks.tsv" | wc -l | tr -d ' ')
    RUN="cd $T/code && python -m tools.t406.decomposition"
    if [ "$H" = nibi ]; then
      RES=(--cpus-per-task=2 --mem=32G); ARR="0-$((n - 1))"
    else   # Fir: 4000 MB per core; arrays %12; two bad nodes
      RES=(--cpus-per-task=6 --mem=24000M --exclude=fc10713,fc10715); ARR="0-$((n - 1))%12"
    fi
    cmd="sbatch --parsable --account=def-maxwl --gres=none --job-name=t406_D1 ${RES[*]} --time=0:45:00"
    cmd+=" --array=$ARR --output=$T/$H/logs/%x_%A_%a.out"
    cmd+=" --wrap='$ENV; set -euo pipefail; $RUN track --index tracks.tsv --board $B --task-id \$SLURM_ARRAY_TASK_ID --out $T/$H'"
    a=$(remote "$H" "$cmd" | tail -1)
    c=$(remote "$H" "sbatch --parsable --account=def-maxwl --gres=none --job-name=t406_D1_collect --cpus-per-task=1 --mem=4000M --time=0:15:00 --dependency=afterany:$a --output=$T/$H/logs/%x_%j.out --wrap='$ENV; $RUN collect --index tracks.tsv --board $B --out $T/$H'" | tail -1)
    [[ "$a" =~ ^[0-9]+$ && "$c" =~ ^[0-9]+$ ]] || { echo "sbatch on $H failed: '$a' '$c'" >&2; exit 1; }
    printf '%s\t%s\t%s\t%s\n' "$H" "$B" "$a" "$c" >> JOBS.txt.tmp
    echo "2 submit: $H array $a ($n tracks), collect $c"
  done
  mv JOBS.txt.tmp JOBS.txt
fi

# 3. pending / 4. pull
want=(fir); [ -e ../GATE_WRITTEN ] && want+=(nibi)
pending=""; pulled=0
for H in "${want[@]}"; do
  S=$(sfx_of "$H")
  files=(); for t in "${TABLES[@]}"; do files+=("$t"_"$S".tsv); done
  if ! remote "$H" "cd $T/$H && ls ${files[*]} >/dev/null 2>&1"; then
    ids=$(awk -F'\t' -v h="$H" '$1==h{print $3","$4}' JOBS.txt)
    live=$(remote "$H" "squeue -h -o %A -j $ids 2>/dev/null | wc -l" | tail -1)
    if [ "${live:-0}" -gt 0 ]; then pending+="${pending:+ }${ids//,/ }"; continue; fi
    echo "$H: jobs $ids finished but a table is missing under $T/$H; read $T/$H/logs" >&2
    exit 1
  fi
  for f in "${files[@]}"; do
    [ -s "$f" ] && continue
    rsync -a -e 'ssh -o BatchMode=yes' "$H:$T/$H/$f" "$f" || { echo "rsync $f failed" >&2; exit 1; }
    pulled=$((pulled + 1))
  done
done
if [ -n "$pending" ]; then echo "PENDING $pending"; exit 0; fi
echo "PULLED $pulled files"
