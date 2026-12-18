#!/bin/bash
# Submit one job of this lead on Fir and record it in JOBS.tsv. Run from the Mac.
#   submit.sh <name suffix> <cpus> <time> <mem> <array or -> <dependency or -> <env assignments or -> <job.sh args...>
# The cap column is tasks x cpus x time limit.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
X=/scratch/mforooz/t434/leads/strength-targets
NAME=t434_strength-targets_$1; CPUS=$2; TIME=$3; MEM=$4; ARR=$5; DEP=$6; ENVS=$7; shift 7
grep -q "^$NAME	" "$HERE/JOBS.tsv" && { echo "$NAME is already recorded" >&2; exit 2; }
OPTS="--parsable --account=def-maxwl --gres=none --export=ALL --job-name=$NAME --cpus-per-task=$CPUS --time=$TIME --mem=$MEM"
OUT="$X/logs/${NAME}_%j.out"
[ "$ARR" = - ] || { OPTS="$OPTS --array=$ARR"; OUT="$X/logs/${NAME}_%A_%a.out"; }
[ "$DEP" = - ] || OPTS="$OPTS --dependency=$DEP --kill-on-invalid-dep=yes"
OPTS="$OPTS ${SBATCH_EXTRA:-}"
[ "$ENVS" = - ] && ENVS=""
ID=$(ssh -o BatchMode=yes fir "cd $X && env $ENVS sbatch $OPTS --output=$OUT ${JOBSCRIPT:-$X/code/job.sh} $*" 2>/dev/null | tail -1 | cut -d';' -f1)
[[ "$ID" =~ ^[0-9]+$ ]] || { echo "sbatch failed: $ID" >&2; exit 1; }
NT=1
if [ "$ARR" != - ]; then A=${ARR%%%*}; NT=$(( ${A##*-} - ${A%%-*} + 1 )); fi
CAP=$(python3 -c "
h,m,s=[int(x) for x in '$TIME'.split(':')]; print(f'{$NT*$CPUS*(h+m/60+s/3600):.2f}')")
printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$NAME" "$ID" "$ARR" "$CPUS" "$TIME" "$CAP" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$HERE/JOBS.tsv"
echo "$NAME $ID cap $CAP"
