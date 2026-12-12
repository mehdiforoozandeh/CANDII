#!/bin/bash
# t406 D3: reference baselines, the tcfloor reproduction and the Average leak check.
#
#   bash runall.sh
#
# No arguments. Steps (Nibi for the blind side and Max's files, Fir for validation):
#   1. deploy   JOBS.txt absent -> rsync tools/t406 (with common.py) to a frozen per-chunk copy,
#               /scratch/mforooz/t406/baselines/<cluster>/code (not the shared code folder, which
#               other chunks' deploy.sh --delete would empty), and tracks.tsv beside it
#   2. submit   JOBS.txt absent -> per cluster one metadata job, one per-track array and one
#               collect job (afterany on the array); ids -> JOBS.txt. Never resubmits.
#   3. wait     an expected cluster output missing and its job not finished -> `PENDING <ids>`
#   4. pull     the small tables -> this folder, then `baselines.py merge` writes
#               entrants_gwcorr.tsv and average_leak.tsv; `PULLED <n> files`.
# pred_vs_average_blind.tsv (opens no truth, but is a blind table) is waited for and pulled only
# when ../GATE_WRITTEN exists.
# ssh exit 69 or 255 means the tunnel is down: run `hpc up <cluster>`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
[ -x "$PY" ] || PY=python3
ROOT=/scratch/mforooz/t406/baselines
RUN_SCORE=/scratch/mforooz/t399/entry/code/tools/t399/run_score.sh

remote() {   # remote <cluster> <command>
  local rc=0
  ssh -o BatchMode=yes "$1" "$2" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $1 exited $rc: the tunnel is down. Run 'hpc up $1', then rerun." >&2
    exit "$rc"
  fi
  return "$rc"
}

script() {   # script <cluster> <name> <body>: a job script under <ROOT>/<cluster>/jobs/
  local D=$ROOT/$1
  remote "$1" "mkdir -p $D/jobs $D/logs && cat > $D/jobs/$2.sh" <<EOF
#!/bin/bash
set -o pipefail
eval "\$(grep '^ENV=' $RUN_SCORE)"
eval "\$ENV"
set -eu
cd $D/code
I=$D/tracks.tsv
O=$D
$3
EOF
}

# 1-2. deploy and submit
if [ ! -s JOBS.txt ]; then
  for H in nibi fir; do
    remote "$H" "mkdir -p $ROOT/$H/code/tools/t406"
    rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$ROOT/$H/code/tools/t406/" 2>/dev/null
    rsync -a -e 'ssh -o BatchMode=yes' ../tracks.tsv "$H:$ROOT/$H/tracks.tsv" 2>/dev/null
  done
  NB=$(awk -F'\t' 'NR>1 && $1=="blind" && $11==1' ../tracks.tsv | wc -l | tr -d ' ')
  NV=$(awk -F'\t' 'NR>1 && $1=="validation" && $11==1' ../tracks.tsv | wc -l | tr -d ' ')
  PB="python -m tools.t406.baselines"
  script nibi meta "$PB entrants-nibi --index \$I --out \$O
$PB tcfloor --out \$O
$PB leak --index \$I --board blind --average /scratch/mforooz/onion/aux/eic_v1_3_blind_t399_average.h5 --tables /scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M/measurements.tsv --out \$O"
  script nibi predavg "$PB pred-avg-track --index \$I --task \$SLURM_ARRAY_TASK_ID --out \$O"
  script nibi collect "$PB collect --kind predavg --out \$O"
  script fir meta "$PB entrants-fir --index \$I --out \$O
$PB leak --index \$I --board validation --average /scratch/mforooz/onion/aux/eic_v1_3_average.h5 --tables /project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv --positive 5 --out \$O"
  script fir route "$PB route-track --index \$I --task \$SLURM_ARRAY_TASK_ID --out \$O"
  script fir collect "$PB collect --kind route --out \$O"

  S="sbatch --parsable --account=def-maxwl --gres=none"
  N=$ROOT/nibi; F=$ROOT/fir; X="--exclude=fc10713,fc10715"
  j1=$(remote nibi "$S -J t406d3_meta -c 2 --mem=16G -t 1:00:00 -o $N/logs/meta_%j.out $N/jobs/meta.sh")
  j2=$(remote nibi "$S -J t406d3_predavg -c 2 --mem=16G -t 0:30:00 --array=0-$((NB - 1))%20 -o $N/logs/predavg_%A_%a.out $N/jobs/predavg.sh")
  j3=$(remote nibi "$S -J t406d3_collect -c 1 --mem=4G -t 0:15:00 --dependency=afterany:$j2 -o $N/logs/collect_%j.out $N/jobs/collect.sh")
  k1=$(remote fir "$S $X -J t406d3_meta -c 2 --mem=16G -t 1:00:00 -o $F/logs/meta_%j.out $F/jobs/meta.sh")
  k2=$(remote fir "$S $X -J t406d3_route -c 2 --mem=24G -t 0:30:00 --array=0-$((NV - 1))%12 -o $F/logs/route_%A_%a.out $F/jobs/route.sh")
  k3=$(remote fir "$S $X -J t406d3_collect -c 1 --mem=4G -t 0:15:00 --dependency=afterany:$k2 -o $F/logs/collect_%j.out $F/jobs/collect.sh")
  printf 'cluster\tjob\tid\nnibi\tmeta\t%s\nnibi\tpredavg\t%s\nnibi\tcollect\t%s\nfir\tmeta\t%s\nfir\troute\t%s\nfir\tcollect\t%s\n' \
    "$j1" "$j2" "$j3" "$k1" "$k2" "$k3" > JOBS.txt
  echo "2 submit: wrote JOBS.txt"
fi

# 3. wait
WANT_FIR="entrants_long_fir.tsv leak_part_fir.tsv NOTES.txt average_route_val.tsv average_route_summary_val.tsv"
WANT_NIBI="entrants_long_nibi.tsv leak_part_nibi.tsv tcfloor.tsv TCFLOOR_NOTES.txt"
[ -e ../GATE_WRITTEN ] && WANT_NIBI="$WANT_NIBI pred_vs_average_blind.tsv"
pending=""
for H in nibi fir; do
  if [ "$H" = nibi ]; then W=$WANT_NIBI; else W=$WANT_FIR; fi
  miss=$(remote "$H" "cd $ROOT/$H && for f in $W; do [ -s \$f ] || echo \$f; done")
  [ -z "$miss" ] && continue
  ids=$(awk -F'\t' -v h="$H" '$1==h{print $3}' JOBS.txt | paste -sd, -)
  live=$(remote "$H" "sacct -X -n -P -o JobID,State -j $ids" | awk -F'|' '$2 ~ /PENDING|RUNNING|REQUEUED|CONFIGURING|SUSPENDED/{split($1,a,"_"); print a[1]}' | sort -u | paste -sd' ' -)
  if [ -n "$live" ]; then
    pending+="${pending:+ }$live"
  else
    echo "$H: jobs $ids finished but missing: $miss (see $ROOT/$H/logs)" >&2
    exit 1
  fi
done
if [ -n "$pending" ]; then
  echo "PENDING $pending"
  exit 0
fi

# 4. pull
n=0
for H in nibi fir; do
  if [ "$H" = nibi ]; then W=$WANT_NIBI; else W=$WANT_FIR; fi
  for f in $W; do
    rsync -a -e 'ssh -o BatchMode=yes' "$H:$ROOT/$H/$f" "./$f" 2>/dev/null
    n=$((n + 1))
  done
done
PYTHONPATH="$REPO" "$PY" -m tools.t406.baselines merge --index ../tracks.tsv --dir . --repo "$REPO" >&2
echo "PULLED $((n + 2)) files"
