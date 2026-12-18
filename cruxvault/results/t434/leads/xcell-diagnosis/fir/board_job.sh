#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --gres=none
# board_job.sh gw <out root> [arms csv]        array task i = target i of valboard/targets.tsv (5 CPUs, 20000M)
# board_job.sh pilot <out dir>                 array task i = targets 5i..5i+4 (2 CPUs, 8000M)
# board_job.sh collect <out root> <arms csv>   link the 2 Average fills, then the frozen scorer's collect per arm
set -euo pipefail
W=/scratch/mforooz/t434/leads/xcell-diagnosis
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
MODE=${1:?mode}; OUT=${2:?out}
I=${SLURM_ARRAY_TASK_ID:-0}
echo "=== t434 xcell-diagnosis board $MODE job ${SLURM_JOB_ID:-local} task $I host=$(hostname) $(date -u)"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_scorer"
source "$SLURM_TMPDIR/venv_scorer/bin/activate"
pip install -q --no-index h5py
cd "$KIT"
export PYTHONPATH="$KIT/src:$KIT"
case "$MODE" in
  gw) python "$W/code/board.py" gw "$KIT" "$OUT" "$I" ${3:-} ;;
  pilot)
    mapfile -t ALL < <(tail -n +2 /scratch/mforooz/t434/valboard/targets.tsv | cut -f1)
    python "$W/code/board.py" pilot "$KIT" "$OUT" "${ALL[@]:$((I * 5)):5}" ;;
  collect)
    FILL=/scratch/mforooz/t434/valboard/entry_v2
    for a in $(echo "${3:?arms}" | tr , ' '); do
      n=$(ls "$OUT/$a"/scores/validation_C*M*.tsv 2>/dev/null | wc -l)
      [ "$n" -ge 43 ] || { echo "$a: $n of 43 model scores; not collected"; continue; }
      for t in C34M02 C50M02; do ln -sfn "$FILL/scores/validation_$t.tsv" "$OUT/$a/scores/validation_$t.tsv"; done
      python -c 'import sys
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
sys.exit(SE.main(sys.argv[1:]))' collect --out "$OUT/$a" --board validation
      echo "collected $a: $(sed -n 5p "$OUT/$a/SUMMARY.md")"
    done ;;
esac
echo "=== done $(date -u)"
