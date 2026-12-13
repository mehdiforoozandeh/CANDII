#!/bin/bash
# t406 D2 track anatomy: the shape of the predicted, floor and truth -log10 p tracks
# (tools/t406/anatomy.py). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Steps:
#   1. deploy   per cluster with no line in JOBS.txt: tools/t406/deploy.sh, then a frozen copy of
#               tools/t406 to $O/code (other chunks redeploy the shared code dir with --delete;
#               the jobs run from the copy) and the index to $O/tracks.tsv
#   2. submit   per cluster with no line in JOBS.txt: one array task per scored track (2 CPUs,
#               32 GB, 1 h) and one aggregate job after it (afterany). Blind on Nibi (51 tracks:
#               capped entry, floor, truth; no oracle), validation on Fir (43 tracks; %12, bad
#               nodes excluded). Appends `cluster board array_id aggregate_id` to JOBS.txt.
#               Never resubmits.
#   3. pending  an output missing on a cluster and its jobs not finished -> `PENDING <ids>`, exit 0
#   4. pull     anatomy_val.tsv and anatomy_by_assay_val.tsv always; the *_blind.tsv pair only
#               when ../GATE_WRITTEN exists (R1 commits the gate table first). Last line
#               `PULLED <n> files` (n = pulled tables present here)
# Outputs: /scratch/mforooz/t406/anatomy/<cluster>/ (deviation from AGENTS.md 4.11 rule 4, as the
# t406 top-level runall.sh). ssh exit 69 or 255 means the tunnel is down: run `hpc up <cluster>`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
INDEX=../tracks.tsv
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py'

remote() {  # remote <cluster> <command>
  local rc=0
  ssh -o BatchMode=yes "$1" "$2" || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $1 exited $rc: the tunnel is down. Run 'hpc up $1', then rerun." >&2
    exit "$rc"
  fi
  return "$rc"
}

outdir() { echo "/scratch/mforooz/t406/anatomy/$1"; }
tagof() { [ "$1" = blind ] && echo blind || echo val; }

submit() {  # submit <cluster> <board>
  local H=$1 B=$2 O; O=$(outdir "$1")
  local tag; tag=$(tagof "$B")
  local n; n=$(awk -F'\t' -v b="$B" 'NR>1 && $1==b && $11=="1"' "$INDEX" | wc -l | tr -d ' ')
  local extra="" lim=""
  if [ "$H" = fir ]; then extra="--exclude=fc10713,fc10715"; lim="%12"; fi
  bash "$REPO/tools/t406/deploy.sh" "$H" >&2
  remote "$H" "mkdir -p $O/code/tools/t406 $O/logs"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' \
    "$REPO/tools/t406/" "$H:$O/code/tools/t406/" >&2
  rsync -a -e 'ssh -o BatchMode=yes' "$INDEX" "$H:$O/tracks.tsv" >&2
  remote "$H" "cat > $O/job_track.sh" <<EOF
#!/bin/bash
$ENV
set -euo pipefail
cd $O/code
python -m tools.t406.anatomy track --index $O/tracks.tsv --board $B --task \$SLURM_ARRAY_TASK_ID --out $O
EOF
  remote "$H" "cat > $O/job_agg.sh" <<EOF
#!/bin/bash
$ENV
set -euo pipefail
cd $O/code
python -m tools.t406.anatomy aggregate --index $O/tracks.tsv --board $B --out $O
EOF
  local A G
  A=$(remote "$H" "sbatch --parsable --account=def-maxwl --gres=none --job-name=t406_anat_$tag \
    --array=0-$((n - 1))$lim --time=01:00:00 --cpus-per-task=2 --mem=32000M $extra \
    --output=$O/logs/track_%A_%a.out $O/job_track.sh")
  A=${A%%;*}
  G=$(remote "$H" "sbatch --parsable --account=def-maxwl --gres=none --job-name=t406_anat_${tag}_agg \
    --dependency=afterany:$A --time=00:30:00 --cpus-per-task=1 --mem=8000M $extra \
    --output=$O/logs/agg_%j.out $O/job_agg.sh")
  G=${G%%;*}
  printf '%s\t%s\t%s\t%s\n' "$H" "$B" "$A" "$G" >> JOBS.txt
  echo "2 submit: $H $B: $n tasks, array $A, aggregate $G"
}

# 1-2. deploy and submit
for pair in nibi:blind fir:validation; do
  H=${pair%%:*}; B=${pair#*:}
  if [ ! -f JOBS.txt ] || ! awk -F'\t' -v h="$H" '$1==h{f=1} END{exit !f}' JOBS.txt; then
    submit "$H" "$B"
  fi
done

# 3. pending
pending=""
while IFS=$'\t' read -r H B A G; do
  O=$(outdir "$H"); tag=$(tagof "$B")
  if remote "$H" "test -s $O/anatomy_$tag.tsv && test -s $O/anatomy_by_assay_$tag.tsv" </dev/null; then
    continue
  fi
  st=$(remote "$H" "sacct -j $A,$G -X -n -o State" </dev/null | tr -s ' \n' ' ')
  case "$st" in
    *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) pending+="${pending:+ }$A $G" ;;
    *) echo "$H $B: jobs $A $G finished ($st) without anatomy_$tag.tsv; see $O/logs" >&2; exit 1 ;;
  esac
done < JOBS.txt
if [ -n "$pending" ]; then
  echo "PENDING $pending"
  exit 0
fi

# 4. pull
want=("fir:$(outdir fir)/anatomy_val.tsv" "fir:$(outdir fir)/anatomy_by_assay_val.tsv")
if [ -e ../GATE_WRITTEN ]; then
  want+=("nibi:$(outdir nibi)/anatomy_blind.tsv" "nibi:$(outdir nibi)/anatomy_by_assay_blind.tsv")
fi
n=0
for w in "${want[@]}"; do
  H=${w%%:*}; r=${w#*:}; l=$(basename "$r")
  if [ ! -s "$l" ]; then
    rsync -a -e 'ssh -o BatchMode=yes' "$H:$r" "$l" || { echo "rsync $H:$r failed" >&2; exit 1; }
  fi
  n=$((n + 1))
done
echo "PULLED $n files"
