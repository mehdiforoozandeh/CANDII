#!/bin/bash
# t434 rendering lead (Fir). Code: the kit (read-only repo code) plus $X/code/rendering.py
# (tools/t434/rendering.py of exp/t434-lead-rendering). Writes only under $X.
#   rendering_job.sh pilot <kit> <tag> <weights> <kinds>   array task i = target i of targets.tsv
#   rendering_job.sh gw <kit> <tag> <weight> <kind>        array task i = row i of entry.tsv; the
#       rendering genome-wide, then the frozen scorer's `score` -> $X/<tag>/scores (as capsweep_job.sh)
#   rendering_job.sh collect <kit> <tag>                   the board of $X/<tag> (2 Average fills linked)
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}; KIT=${2:?kit}; TAG=${3:?tag}
TASK=${SLURM_ARRAY_TASK_ID:-0}
X=/scratch/mforooz/t434/leads/rendering
W=/scratch/mforooz/t434/valboard
FILL=$W/entry_v2
echo "=== t434 rendering $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_r"
source "$SLURM_TMPDIR/venv_r/bin/activate"
pip install -q --no-index h5py
cd "$KIT"
export PYTHONPATH="$KIT/src:$KIT"
RD="python $X/code/rendering.py"
case "$MODE" in
  pilot)
    t0=$(date +%s)
    $RD pilot --task-id "$TASK" --weights "${4:?weights}" --kinds "${5:?kinds}" --out "$X/$TAG"
    echo "TIMING task $TASK s=$(($(date +%s) - t0))" ;;
  gw)
    WT=${4:?weight}; KIND=${5:?kind}
    row=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1, $2, $3}' "$W/entry.tsv")
    read -r TRACK ROWKIND J <<< "$row"
    [ "$ROWKIND" = model ] || { echo "task $TASK: $TRACK is not a model row"; exit 0; }
    OUT=$X/$TAG; S=$OUT/scores/validation_$TRACK.tsv
    [ -s "$S" ] && { echo "skip $TRACK"; exit 0; }
    t0=$(date +%s)
    $RD gw --task-id "$J" --weight "$WT" --kind "$KIND" --out "$OUT"
    python - "$OUT" "$TRACK" <<'PY'
import sys
from pathlib import Path
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
out, track = Path(sys.argv[1]), sys.argv[2]
SE.score(out, "validation", track, out / "raw" / track / f"{track}.npy")
PY
    [ -s "$S" ] || { echo "$TRACK: no score file" >&2; exit 1; }
    rm -f "$OUT/raw/$TRACK/$TRACK.npy"
    echo "TIMING $TRACK s=$(($(date +%s) - t0))" ;;
  collect)
    OUT=$X/$TAG
    n=$(ls "$OUT"/scores/validation_C*M*.tsv 2>/dev/null | wc -l)
    [ "$n" -ge 43 ] || { echo "$n of 43 model scores" >&2; exit 1; }
    for t in C34M02 C50M02; do ln -sfn "$FILL/scores/validation_$t.tsv" "$OUT/scores/validation_$t.tsv"; done
    python -c 'import sys
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
sys.exit(SE.main(sys.argv[1:]))' collect --out "$OUT" --board validation
    sed -n 5p "$OUT/SUMMARY.md" ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
