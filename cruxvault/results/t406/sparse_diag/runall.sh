#!/bin/bash
# t406 S2: the four wave-1 validation diagnostics (decomposition, anatomy, baselines route,
# conversion) rerun, with tools/t406 unchanged, on the S1 sparse prediction
# (index ../sparse/tracks_sparse.tsv: 43 scored validation tracks, entry val_t401_seed0_sparse).
#
#   bash runall.sh
#
# No arguments, no environment variables. Fir only; no blind file is opened. Steps:
#   1. deploy   JOBS.txt absent -> rsync tools/t406 to the frozen copy $D/code (never deploy.sh)
#               and the index to $D/tracks_sparse.tsv
#   2. submit   per diagnostic with no line in JOBS.txt: one array task per track (%12) plus one
#               collect job (afterany), with the wave-1 Fir resource lines:
#                 decomposition  track     6 CPUs 24000M 0:45  | collect   1 CPU 4000M 0:15
#                 anatomy        track     2 CPUs 32000M 1:00  | aggregate 1 CPU 8000M 0:30
#                 baselines      route     2 CPUs 24G    0:30  | collect   1 CPU 4G    0:15
#                 conversion     run       5 CPUs 16G    1:30  | collect   1 CPU 4G    0:20
#               Appends `diagnostic array_id collect_id` to JOBS.txt. Never resubmits.
#   3. pending  an output missing and a recorded job still in squeue -> `PENDING <ids>`, exit 0
#               (squeue, not sacct: Fir's accounting database refused connections on 2026-12-08)
#   4. pull     the wave-1 table names with `_sparse` before `.tsv` (e.g.
#               variants_summary_val.tsv -> variants_summary_val_sparse.tsv). `PULLED <n> files`.
# Cluster outputs: $D/<diagnostic>/. ssh exit 69 or 255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
H=fir
B=validation
D=/scratch/mforooz/t406/sparse_diag/fir
INDEX=../sparse/tracks_sparse.tsv
I=$D/tracks_sparse.tsv
X=--exclude=fc10713,fc10715,fc30238
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py'
DIAGS=(decomposition anatomy baselines conversion)
want() {  # want <diagnostic>: the wave-1 table stems it writes
  case $1 in
    decomposition) echo "decomposition_val decomposition_by_assay_val decomposition_by_inputs_val lag_scan_val per_chrom_val window_edge_val" ;;
    anatomy)       echo "anatomy_val anatomy_by_assay_val" ;;
    baselines)     echo "average_route_val average_route_summary_val" ;;
    conversion)    echo "variants_val variants_summary_val checks_val" ;;
  esac
}

remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2
    exit "$rc"
  fi
  return "$rc"
}
has() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{f=1} END{exit !f}' JOBS.txt; }

job() {  # job <diagnostic> <name> <python command>: write $D/<diagnostic>/<name>.sh
  remote "mkdir -p $D/$1/logs && cat > $D/$1/$2.sh" <<EOF
#!/bin/bash
$ENV
set -euo pipefail
cd $D/code
O=$D/$1
T=\$(awk -F'\t' 'NR>1 && \$1=="$B" && \$11=="1"{print \$2}' $I | sed -n "\$((\${SLURM_ARRAY_TASK_ID:-0} + 1))p")
$3
EOF
}

submit() {  # submit <diagnostic> <array resources> <collect resources>
  local a c
  a=$(remote "sbatch --parsable --account=def-maxwl --gres=none $X --job-name=t406_S2_$1 \
    --array=0-$((N - 1))%12 $2 --output=$D/$1/logs/track_%A_%a.out $D/$1/track.sh")
  a=${a%%;*}
  c=$(remote "sbatch --parsable --account=def-maxwl --gres=none $X --job-name=t406_S2_$1_collect \
    --dependency=afterany:$a $3 --output=$D/$1/logs/collect_%j.out $D/$1/collect.sh")
  c=${c%%;*}
  [[ "$a" =~ ^[0-9]+$ && "$c" =~ ^[0-9]+$ ]] || { echo "sbatch $1 failed: '$a' '$c'" >&2; exit 1; }
  printf '%s\t%s\t%s\n' "$1" "$a" "$c" >> JOBS.txt
  echo "2 submit: $1 array $a ($N tracks), collect $c" >&2
}

N=$(awk -F'\t' -v b="$B" 'NR>1 && $1==b && $11=="1"' "$INDEX" | wc -l | tr -d ' ')

# 1. deploy (only before the first submission; queued jobs read this copy)
if [ ! -s JOBS.txt ]; then
  remote "mkdir -p $D/code/tools/t406"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$D/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' "$INDEX" "$H:$I"
  echo "1 deploy: tools/t406 -> $H:$D/code ($N tracks)" >&2
fi

# 2. submit
if ! has decomposition; then
  job decomposition track "python -m tools.t406.decomposition track --index $I --board $B --task-id \$SLURM_ARRAY_TASK_ID --out \$O"
  job decomposition collect "python -m tools.t406.decomposition collect --index $I --board $B --out \$O"
  submit decomposition "--cpus-per-task=6 --mem=24000M --time=0:45:00" "--cpus-per-task=1 --mem=4000M --time=0:15:00"
fi
if ! has anatomy; then
  job anatomy track "python -m tools.t406.anatomy track --index $I --board $B --task \$SLURM_ARRAY_TASK_ID --out \$O"
  job anatomy collect "python -m tools.t406.anatomy aggregate --index $I --board $B --out \$O"
  submit anatomy "--cpus-per-task=2 --mem=32000M --time=1:00:00" "--cpus-per-task=1 --mem=8000M --time=0:30:00"
fi
if ! has baselines; then
  job baselines track "python -m tools.t406.baselines route-track --index $I --task \$SLURM_ARRAY_TASK_ID --out \$O"
  job baselines collect "python -m tools.t406.baselines collect --kind route --out \$O"
  submit baselines "--cpus-per-task=2 --mem=24G --time=0:30:00" "--cpus-per-task=1 --mem=4G --time=0:15:00"
fi
if ! has conversion; then
  job conversion track "python -m tools.t406.conversion run --index $I --track \$T --out \$O"
  job conversion collect "python -m tools.t406.conversion collect --index $I --out \$O"
  submit conversion "--cpus-per-task=5 --mem=16G --time=1:30:00" "--cpus-per-task=1 --mem=4G --time=0:20:00"
fi

# 3. pending
live_jobs=" $(remote "squeue -h -u \$USER -o %F" | sort -u | tr '\n' ' ')"
pending=""
for d in "${DIAGS[@]}"; do
  miss=$(remote "cd $D/$d && for f in $(want $d); do [ -s \$f.tsv ] || echo \$f; done")
  [ -z "$miss" ] && continue
  ids=$(awk -F'\t' -v k="$d" '$1==k{print $2, $3}' JOBS.txt)
  live=""
  for j in $ids; do [[ "$live_jobs" == *" $j "* ]] && live+="${live:+ }$j"; done
  if [ -z "$live" ]; then
    echo "$d: jobs $ids left the queue but missing: $miss (see $D/$d/logs)" >&2
    exit 1
  fi
  pending+="${pending:+ }$live"
done
if [ -n "$pending" ]; then echo "PENDING $pending"; exit 0; fi

# 4. pull
n=0
for d in "${DIAGS[@]}"; do
  for f in $(want $d); do
    [ -s "${f}_sparse.tsv" ] || rsync -a -e 'ssh -o BatchMode=yes' "$H:$D/$d/$f.tsv" "${f}_sparse.tsv"
    [ -s "${f}_sparse.tsv" ] && n=$((n + 1))
  done
done
echo "PULLED $n files"
