#!/bin/bash
# Submit one stage of the t434 data study to Fir, from the repo root on the laptop.
#   bash tools/t434/gaze/submit.sh <stage> <cpus> <hours> [threads per process] [dependency job id]
# Syncs the code, passes the t434 budget gate (cpus x hours), submits, and ledgers the job.
set -euo pipefail
stage=$1; cpus=$2; hours=$3; thr=${4:-1}; dep=${5:-}
G=/scratch/mforooz/t434/gaze
L=cruxvault/results/t434/next/gaze/JOBS.tsv
python -m tools.t434.budget gate --add $((cpus * hours))
ssh -o BatchMode=yes fir "mkdir -p $G/code/tools/t434/gaze $G/logs $G/out $G/fig && touch $G/code/tools/__init__.py $G/code/tools/t434/__init__.py"
rsync -a -e 'ssh -o BatchMode=yes' tools/t434/gaze/ "fir:$G/code/tools/t434/gaze/"
id=$(ssh -o BatchMode=yes fir "sbatch --parsable --account=def-maxwl --gres=none --job-name=t434_gaze_$stage \
  --cpus-per-task=$cpus --mem=$((cpus * 4000))M --time=$hours:00:00 ${dep:+--dependency=afterok:$dep} \
  --output=$G/logs/$stage-%j.log $G/code/tools/t434/gaze/job.sh $stage $thr" | tail -1 | cut -d';' -f1)
[[ "$id" =~ ^[0-9]+$ ]] || { echo "not submitted: $id"; exit 1; }
[ -f "$L" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$L"
printf 't434_gaze_%s\tfir\t%s\t\t%s\t%s:00:00\t%s\t%s\n' "$stage" "$id" "$cpus" "$hours" "$((cpus * hours))" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$L"
echo "$stage $id"
