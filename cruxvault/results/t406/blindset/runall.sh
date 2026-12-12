#!/bin/bash
# t406 D5 blind-set diagnosis (tools/t406/blindset_diag.py): why miniCANDI's lead over the EIC
# p-value Average shrinks from validation to blind. Descriptive only. Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Steps (each skipped when its output exists):
#   1. submit   per cluster with no line in JOBS.txt. Nibi: one array task per scored blind track
#               (1 CPU, 32 GB, 1 h, %12) and a collect job after it (afterany). Fir: one truth
#               statistics job over the 43 validation and 14 PE fold truths. Never resubmits.
#               JOBS.txt lines starting `cancelled_` were cancelled while pending and never ran.
#   2. meta     meta_fir.tsv (Fir eic_v1_3 measurements: validation and PE fold targets) and
#               meta_nibi.tsv (Nibi eic_v1_3_blind_t399, uncapped: blind targets); metadata only
#   3. pending  an output missing on a cluster and its jobs not finished -> `PENDING <ids>`, exit 0
#   4. pull     blind_metrics.tsv, blind_per_chrom.tsv (Nibi), truth_props_fir.tsv (Fir)
#   5. analyze  every summary table, on this machine, from the pulled and the committed t406 tables
#   6. manifest MANIFEST.tsv when absent, then re-hash every row (exit 1 on a mismatch)
# Cluster outputs: /scratch/mforooz/t406/blindset/<cluster>/ (the t406 deviation from AGENTS.md
# 4.11 rule 4). ssh exit 69 or 255 means the tunnel is down: run `hpc up <cluster>`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
T406=..
INDEX=../tracks.tsv
PY=${CONDA_PREFIX:-/Users/mforooz/miniforge3/envs/candii}/bin/python
[ -x "$PY" ] || PY=$(command -v python3)
FIR_TABLE=/project/6014832/mforooz/ONION/tables/eic_v1_3/measurements.tsv
NIBI_TABLE=/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399/measurements.tsv
PEFOLD_ROOT=/scratch/mforooz/t406/pefold
PI_PAIRS=/scratch/maxwl/epi_imputation/s04/track_pairs.tsv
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

outdir() { echo "/scratch/mforooz/t406/blindset/$1"; }

deploy() {  # deploy <cluster>: a frozen copy of tools/t406 and the index under the output dir
  local O; O=$(outdir "$1")
  remote "$1" "mkdir -p $O/code/tools/t406 $O/logs"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' \
    "$REPO/tools/t406/" "$1:$O/code/tools/t406/" >&2
  rsync -a -e 'ssh -o BatchMode=yes' "$INDEX" "$1:$O/tracks.tsv" >&2
}

submit_nibi() {
  local H=nibi O; O=$(outdir nibi)
  local n; n=$(awk -F'\t' 'NR>1 && $1=="blind" && $11=="1"' "$INDEX" | wc -l | tr -d ' ')
  deploy "$H"
  remote "$H" "cat > $O/job_track.sh" <<EOF
#!/bin/bash
$ENV
set -euo pipefail
cd $O/code
python -m tools.t406.blindset_diag blind --index $O/tracks.tsv --task \$SLURM_ARRAY_TASK_ID --out $O
EOF
  remote "$H" "cat > $O/job_collect.sh" <<EOF
#!/bin/bash
$ENV
set -euo pipefail
cd $O/code
python -m tools.t406.blindset_diag collect --out $O
EOF
  local A G
  A=$(remote "$H" "sbatch --parsable --account=def-maxwl --gres=none --job-name=t406_bset \
    --array=0-$((n - 1))%12 --time=01:00:00 --cpus-per-task=1 --mem=32000M \
    --output=$O/logs/track_%A_%a.out $O/job_track.sh")
  A=${A%%;*}
  G=$(remote "$H" "sbatch --parsable --account=def-maxwl --gres=none --job-name=t406_bset_col \
    --dependency=afterany:$A --time=00:15:00 --cpus-per-task=1 --mem=4000M \
    --output=$O/logs/collect_%j.out $O/job_collect.sh")
  G=${G%%;*}
  printf '%s\t%s\t%s\t%s\n' nibi blind "$A" "$G" >> JOBS.txt
  echo "1 submit: nibi: $n tasks, array $A, collect $G"
}

submit_fir() {
  local H=fir O; O=$(outdir fir)
  deploy "$H"
  remote "$H" "cat > $O/job_truth.sh" <<EOF
#!/bin/bash
$ENV
set -euo pipefail
cd $O/code
python -m tools.t406.blindset_diag truthprops --index $O/tracks.tsv --pefold-root $PEFOLD_ROOT --out $O
EOF
  local A
  A=$(remote "$H" "sbatch --parsable --account=def-maxwl --gres=none --job-name=t406_bset_truth \
    --time=02:00:00 --cpus-per-task=4 --mem=16000M --exclude=fc10713,fc10715 \
    --output=$O/logs/truth_%j.out $O/job_truth.sh")
  A=${A%%;*}
  printf '%s\t%s\t%s\t%s\n' fir truthprops "$A" "-" >> JOBS.txt
  echo "1 submit: fir: truth statistics job $A"
}

# 1. submit
has() { [ -f JOBS.txt ] && awk -F'\t' -v h="$1" '$1==h{f=1} END{exit !f}' JOBS.txt; }
has nibi || submit_nibi
has fir || submit_fir

# 2. meta (metadata columns only, by measurement id)
COLS='measurement_id cell in_eic depth_reads run_type read_length nsc rsc frip'
extract() {  # extract <cluster> <table> <ids file> <out>
  local ids; ids=$(tr '\n' ' ' < "$3")
  remote "$1" "awk -F'\t' -v want='$ids' -v cols='$COLS' 'BEGIN{n=split(want,w,\" \"); for(i=1;i<=n;i++) W[w[i]]=1; m=split(cols,c,\" \")} NR==1{for(i=1;i<=NF;i++) H[\$i]=i; s=\"\"; for(j=1;j<=m;j++) s=s (j>1?\"\t\":\"\") c[j]; print s; next} (\$1 in W){s=\"\"; for(j=1;j<=m;j++) s=s (j>1?\"\t\":\"\") \$(H[c[j]]); print s}' $2" > "$4.tmp"
  mv "$4.tmp" "$4"
}
if [ ! -s meta_fir.tsv ]; then
  tmp=$(mktemp)
  { awk -F'\t' 'NR>1 && $1=="validation" && $11=="1"{print $7}' "$INDEX"
    awk -F'\t' 'NR>1{print $12}' "$T406/pefold/fold_members.tsv"; } | sort -u > "$tmp"
  extract fir "$FIR_TABLE" "$tmp" meta_fir.tsv
  rm -f "$tmp"
  echo "2 meta: meta_fir.tsv $(($(wc -l < meta_fir.tsv) - 1)) rows"
fi
if [ ! -s meta_nibi.tsv ]; then
  tmp=$(mktemp)
  awk -F'\t' 'NR>1 && $1=="blind" && $11=="1"{print $7}' "$INDEX" | sort -u > "$tmp"
  extract nibi "$NIBI_TABLE" "$tmp" meta_nibi.tsv
  rm -f "$tmp"
  echo "2 meta: meta_nibi.tsv $(($(wc -l < meta_nibi.tsv) - 1)) rows"
fi
# the PI's own comparisons of blind truth constructions, accessibility rows only (read, not rebuilt)
if [ ! -s pi_truth_pairs_access.tsv ]; then
  remote nibi "awk -F'\t' 'NR==1 || \$4==\"M01\" || \$4==\"M02\"' $PI_PAIRS" > pi_truth_pairs_access.tsv.tmp
  mv pi_truth_pairs_access.tsv.tmp pi_truth_pairs_access.tsv
  echo "2 meta: pi_truth_pairs_access.tsv $(($(wc -l < pi_truth_pairs_access.tsv) - 1)) rows"
fi

# 3. pending
pending=""
while IFS=$'\t' read -r H B A G; do
  case "$H" in nibi|fir) ;; *) continue ;; esac   # cancelled_* lines: never started, kept as record
  O=$(outdir "$H")
  if [ "$H" = nibi ]; then f="$O/blind_metrics.tsv $O/blind_per_chrom.tsv"; ids="$A,$G"
  else f="$O/truth_props_fir.tsv"; ids="$A"; fi
  ok=1
  for x in $f; do remote "$H" "test -s $x" </dev/null || ok=0; done
  [ "$ok" = 1 ] && continue
  st=$(remote "$H" "sacct -j $ids -X -n -o State" </dev/null | tr -s ' \n' ' ')
  case "$st" in
    *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) pending+="${pending:+ }${ids/,/ }" ;;
    *) echo "$H: jobs $ids finished ($st) without $f; see $O/logs" >&2; exit 1 ;;
  esac
done < JOBS.txt
if [ -n "$pending" ]; then
  echo "PENDING $pending"
  exit 0
fi

# 4. pull
for w in "nibi:$(outdir nibi)/blind_metrics.tsv" "nibi:$(outdir nibi)/blind_per_chrom.tsv" \
         "fir:$(outdir fir)/truth_props_fir.tsv"; do
  H=${w%%:*}; r=${w#*:}; l=$(basename "$r")
  [ -s "$l" ] || rsync -a -e 'ssh -o BatchMode=yes' "$H:$r" "$l" || { echo "rsync $H:$r failed" >&2; exit 1; }
done
echo "4 pull: done"

# 5. analyze
if [ ! -s q4_worst_chrom.tsv ]; then
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t406.blindset_diag analyze \
     --t406 cruxvault/results/t406 --out cruxvault/results/t406/blindset)
fi

# 6. manifest
hash() { shasum -a 256 "$1" | cut -d' ' -f1; }
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in $(ls *.tsv *.txt *.md runall.sh 2>/dev/null | grep -v '^MANIFEST.tsv$' | sort); do
      printf 'blindset/%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(hash "$f")"
    done
  } > MANIFEST.tsv
fi
bad=0
while IFS=$'\t' read -r p b s w; do
  [ "$p" = path ] && continue
  f=${p#blindset/}
  if [ "$w" = git ] && [ "$(hash "$f")" != "$s" ]; then echo "MISMATCH $p" >&2; bad=1; fi
done < MANIFEST.tsv
[ "$bad" = 0 ] || exit 1
echo "6 check: every MANIFEST row matches"
