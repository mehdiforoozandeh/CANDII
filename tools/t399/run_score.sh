#!/bin/bash
# t399: the t390 EIC entry boards on extension counts (tools/t399/score_ext.py). A copy of
# tools/eic_entry/run_entry.sh (t390 branch) with the scorer swapped; the boards, the truth caches
# and the entrant scores are t390's.
#
#   bash run_score.sh deploy <fir|nibi>          (on the Mac) code -> $ROOT/code: the t390
#        branch's tools/eic_entry and scorer modules (git archive), plus this branch's
#        signal_from_counts.py and tools/t399
#   bash run_score.sh floor <cov_ext.tsv> <out> [tracks]   observed extension counts as the entry
#        (make-test --from-cov, then run); BOARD=validation for the validation board
#   bash run_score.sh submit <pred> <cov_ext.tsv> <out> [tracks]   predictions, then collect
#   bash run_score.sh collect <out> [dependency ids]
# TIME=<h:mm:ss> sets the per-track wall time (default 2:00:00; a blind track can need more).
# SCORER=overlap runs score_entry.py itself (overlap counts, the t390 boards), for the reference floor.
# ROOT (default /scratch/mforooz/t399/entry) holds code/ and the outputs.
set -euo pipefail
ROOT=${ROOT:-/scratch/mforooz/t399/entry}
CODE=$ROOT/code
SE="python $CODE/tools/t399/score_ext.py"
[ "${SCORER:-ext}" = overlap ] && SE="python $CODE/tools/eic_entry/score_entry.py"   # the t390 rule, unchanged
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py'
case $(hostname -f) in *fir*) export EIC_CLUSTER=fir ;; *) export EIC_CLUSTER=nibi ;; esac

sub() {   # sub <out> <name> <mem> <time> <dependency or ""> <command>
  local out=$1 name=$2 mem=$3 time=$4 dep=$5; shift 5
  local d=(); [ -n "$dep" ] && d=(--dependency=afterany:$dep)
  local cpus=2
  [ "$EIC_CLUSTER" = fir ] && cpus=$(( (${mem%G} * 1024 + 3999) / 4000 ))
  sbatch --parsable --account=def-maxwl --gres=none --job-name="$name" --cpus-per-task=$cpus \
    --mem="$mem" --time="$time" --output="$out/logs/%x_%j.out" "${d[@]}" \
    --wrap="$ENV; set -euo pipefail; $*"
}
collect() { sub "$1" t399_collect 8G 0:30:00 "$2" "$SE collect --out $1 ${BOARD:+--board $BOARD}"; }

case "${1:?usage}" in
deploy)
  W=$(cd "$(dirname "$0")/../.." && pwd)
  H=${2:?deploy fir|nibi}
  T=$(mktemp -d)
  git -C "$W" archive origin/implementation/t390-eic-blind-scoring tools/eic_entry \
    tools/onion_eval/__init__.py tools/onion_eval/eic_score.py tools/t112/bin25.py \
    src/candi/store/pval_from_counts.py src/candi/bench/annotations.py src/candi/bench/assets \
    | tar -x -C "$T"
  cp "$W/tools/onion_eval/signal_from_counts.py" "$T/tools/onion_eval/"
  mkdir -p "$T/tools/t399" && cp "$W"/tools/t399/*.py "$W"/tools/t399/*.sh "$T/tools/t399/"
  ssh -o BatchMode=yes "$H" "mkdir -p $CODE"
  rsync -a -e 'ssh -o BatchMode=yes' "$T/" "$H:$CODE/"
  rm -rf "$T"
  ;;
floor)
  COV=${2:?cov}; OUT=${3:?out}; shift 3
  TR=("$@"); [ ${#TR[@]} -gt 0 ] || TR=($(awk -F'\t' 'NR > 1 {print $1}' "$COV"))
  mkdir -p "$OUT/logs" "$OUT/cov" "$OUT/pred"
  MEM=48G; [ "${BOARD:-}" = validation ] && MEM=24G
  IDS=""
  for T in "${TR[@]}"; do
    J=$(sub "$OUT" t399_floor_$T $MEM "${TIME:-2:00:00}" "" "$SE make-test --track $T --from-cov $COV --pred $OUT/pred --cov $OUT/cov/$T.tsv && \
$SE run --pred $OUT/pred --cov $OUT/cov/$T.tsv --track $T --out $OUT ${BOARD:+--board $BOARD}")
    IDS=${IDS:+$IDS:}$J; echo "$T $J" | tee -a "$OUT/JOBS.txt"
  done
  echo "collect $(collect "$OUT" "$IDS")" | tee -a "$OUT/JOBS.txt"
  ;;
submit)
  PRED=${2:?pred}; COV=${3:?cov}; OUT=${4:?out}; shift 4
  TR=("$@"); [ ${#TR[@]} -gt 0 ] || TR=($(awk -F'\t' 'NR > 1 {print $1}' "$COV"))
  mkdir -p "$OUT/logs"; cp "$COV" "$OUT/covariates.tsv"
  MEM=48G; [ "${BOARD:-}" = validation ] && MEM=24G
  IDS=""
  for T in "${TR[@]}"; do
    J=$(sub "$OUT" t399_score_$T $MEM "${TIME:-2:00:00}" "" "$SE run --pred $PRED --cov $OUT/covariates.tsv --track $T --out $OUT ${MODE:+--mode $MODE} ${BOARD:+--board $BOARD}")
    IDS=${IDS:+$IDS:}$J; echo "$T $J" | tee -a "$OUT/JOBS.txt"
  done
  echo "collect $(collect "$OUT" "$IDS")" | tee -a "$OUT/JOBS.txt"
  ;;
collect)
  OUT=${2:?out}; mkdir -p "$OUT/logs"
  echo "collect $(collect "$OUT" "${3:-}")" | tee -a "$OUT/JOBS.txt"
  ;;
esac
