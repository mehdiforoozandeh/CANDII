#!/bin/bash
# Job body of the miniCANDI hyperparameter search. Runs on Fir from
# /scratch/mforooz/t434/leads/hpo/code; submitted only by gate.py. Writes only under $W.
#   job.sh smoke <run> <seed>      300-step training of the base config, 3 targets on chr21, scores
#   job.sh long <run> <seed>       same as trial, with a config of 5,000 steps (the proxy test)
#   job.sh trial <run> <seed>      proxy training ($W/configs/<run>.json), all 43 validation
#                                  targets on chr21 (one process), scores -> $W/score/<run>.tsv
#   job.sh predcheck <run> <seed>  one track of a finished run predicted with 2 threads into $W/cores_check,
#                                  compared with the stored cores of the 6-thread single-process layout
#   job.sh full <run> <seed>       full training ($W/configs/<run>.json)
#   job.sh fullresume <run> <seed> as full; a finished run exits at once, an unfinished one resumes
#   job.sh fullscore <run> <seed>  the finished full run on chr8, chr21 (CPUs / 2 processes of
#                                  2 threads), then scores of the run and of the three stored
#                                  seeds of the unchanged model -> $W/score/<run>__*.tsv
# No blind data is read: the split is `val`, the truth cache is the validation cache.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}; RUNNAME=${2:?run}; SEED=${3:?seed}
[[ "$RUNNAME" =~ ^[a-z0-9_]+$ ]] && [[ "$SEED" =~ ^[0-9]+$ ]] || { echo "bad arguments"; exit 2; }
KIT=/project/def-maxwl/mforooz/onion_kit/T434LHPO
W=/scratch/mforooz/t434/leads/hpo
O=/project/def-maxwl/mforooz/ONION
T13=$O/tables/eic_v1_3
EV=$O/eval/eic_v1_3/evalset.json
CFG=$W/configs/$RUNNAME.json
RUN=$W/runs/$RUNNAME/seed$SEED
CPUS=${SLURM_CPUS_PER_TASK:-1}
T0=$(date +%s)
lap() { echo "TIMING $1 s=$(($(date +%s) - T0))"; }
echo "=== t434 hpo $MODE $RUNNAME seed $SEED job ${SLURM_JOB_ID:-local} host=$(hostname) cpus=$CPUS $(date -u)"
set +u; module load python/3.10.13; set -u
virtualenv -q --no-download "$SLURM_TMPDIR/venv_kit"
source "$SLURM_TMPDIR/venv_kit/bin/activate"
pip install -q --no-index --upgrade pip
pip install -q --no-index -r "$KIT/requirements-fir.txt"
pip install -q --no-index --find-links "$KIT/wheels" -r "$KIT/requirements-pypi.txt"
cd "$KIT"
source "$KIT/slurm/_kit_pin.sh"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS="$CPUS"
lap env
train() {
  mkdir -p "$RUN"
  python tools/minicandi/train.py --config "$CFG" --tables "$T13" --seed "$SEED" --out "$RUN" \
    --device cpu --workers $((CPUS - 1))
  [ -f "$RUN/DONE" ] && [ ! -f "$RUN/CAPPED" ] || { echo "training did not finish"; exit 1; }
  lap train
}
case "$MODE" in
  smoke|trial|long)
    TG=$W/code/targets.tsv; [ "$MODE" = smoke ] && TG=$W/code/targets_smoke.tsv
    train
    # prediction: CPUS/2 processes of 2 threads, each takes every P-th target (same code path and
    # same per-target result as one process; only the thread layout differs)
    P=$((CPUS / 2)); N=$(($(wc -l < "$TG") - 1)); export OMP_NUM_THREADS=2
    for w in $(seq 0 $((P - 1))); do
      ( for i in $(seq "$w" "$P" $((N - 1))); do
          python -m tools.t434.core predict --kit "$KIT" --run "$RUN" --tables "$T13" \
            --evalset "$EV" --split val --targets "$TG" --task-id "$i" --chroms chr21 \
            --out "$W/cores" || echo "PREDICT FAILED task $i"
        done ) > "$W/logs/${RUNNAME}_s${SEED}_predict_$w.log" 2>&1 &
    done
    wait
    export OMP_NUM_THREADS="$CPUS"
    lap predict
    python "$W/code/score_trial.py" "$KIT" "$TG" chr21 "$W/cores/$RUNNAME/seed$SEED/val" \
      "$W/score/$RUNNAME.tsv"
    cp "$RUN/run.json" "$W/score/$RUNNAME.run.json"
    lap score ;;
  predcheck)
    TG=$W/code/targets.tsv; export OMP_NUM_THREADS=2
    python -m tools.t434.core predict --kit "$KIT" --run "$RUN" --tables "$T13" --evalset "$EV" \
      --split val --targets "$TG" --task-id 0 --chroms chr21 --out "$W/cores_check"
    python - "$KIT" "$W/cores_check/$RUNNAME/seed$SEED/val" "$W/cores/$RUNNAME/seed$SEED/val" \
      "$W/score/${RUNNAME}.predcheck.txt" <<'PY'
import sys, glob, numpy as np
kit, new, old, out = sys.argv[1:5]
sys.path[:0] = [kit + "/src", kit]
from tools.t434 import recipe as R
res = []
for f in sorted(glob.glob(new + "/*.h5")):
    g = f.replace(new, old)
    a = R.load_core(f, ["chr21"])[1]["chr21"][0]; b = R.load_core(g, ["chr21"])[1]["chr21"][0]
    a, b = np.asarray(a, np.float64), np.asarray(b, np.float64)
    res.append(f"{f.split('/')[-1]} n={a.size} max_abs_diff={np.abs(a-b).max():.3e} "
               f"mean_abs_diff={np.abs(a-b).mean():.3e} mean_abs_value={np.abs(b).mean():.3e} "
               f"corr={np.corrcoef(a, b)[0,1]:.8f}")
open(out, "w").write("\n".join(res) + "\n"); print("\n".join(res))
PY
    ;;
  full|fullresume)
    train
    cp "$RUN/run.json" "$W/score/$RUNNAME.run.json" ;;
  fullscore)
    TG=$W/code/targets.tsv
    [ -f "$RUN/DONE" ] && [ ! -f "$RUN/CAPPED" ] || { echo "$RUN is not finished"; exit 1; }
    P=$((CPUS / 2)); export OMP_NUM_THREADS=2
    N=$(($(wc -l < "$TG") - 1))
    for w in $(seq 0 $((P - 1))); do
      ( for i in $(seq "$w" "$P" $((N - 1))); do
          python -m tools.t434.core predict --kit "$KIT" --run "$RUN" --tables "$T13" \
            --evalset "$EV" --split val --targets "$TG" --task-id "$i" --chroms chr8,chr21 \
            --out "$W/cores" || echo "PREDICT FAILED task $i"
        done ) > "$W/logs/${RUNNAME}_s${SEED}_predict_$w.log" 2>&1 &
    done
    wait
    lap predict
    export OMP_NUM_THREADS="$CPUS"
    python "$W/code/score_trial.py" "$KIT" "$TG" chr8,chr21 \
      "$W/cores/$RUNNAME/seed$SEED/val" "$W/score/${RUNNAME}__s$SEED.tsv"
    for k in 0 1 2; do
      [ -s "$W/score/base_full__s$k.tsv" ] || python "$W/code/score_trial.py" "$KIT" "$TG" \
        chr8,chr21 "/scratch/mforooz/t434/cores/base_mm_nd_trainonly/seed$k/val" \
        "$W/score/base_full__s$k.tsv"
    done
    lap score ;;
  *) echo "mode must be smoke, trial, long, fullresume, predcheck, full or fullscore" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
