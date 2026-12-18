#!/bin/bash
# gwjob.sh score <out root> <arms csv> <factors|-> [index list file]   array task i = target i (or line i+1 of the list)
# gwjob.sh collect <out root> <arms csv>
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
X=/scratch/mforooz/t434/leads/xcell-blendfix
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
MODE=${1:?mode}; OUT=${2:?out}; ARMS=${3:?arms}
I=${SLURM_ARRAY_TASK_ID:-0}
echo "=== $SLURM_JOB_NAME $MODE job ${SLURM_JOB_ID:-local} task $I host=$(hostname) $(date -u)"
set +eu; source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack || exit 3; set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/v"; source "$SLURM_TMPDIR/v/bin/activate"
pip install -q --no-index h5py
cd "$KIT"; export PYTHONPATH="$KIT/src:$KIT"
case "$MODE" in
  score)
    [ -n "${5:-}" ] && I=$(sed -n "$((I + 1))p" "$5")
    python "$X/code/gwboard.py" "$OUT" "$I" "$ARMS" "${4:--}" ;;
  collect)
    FILL=/scratch/mforooz/t434/valboard/entry_v2
    for a in $(echo "$ARMS" | tr , ' '); do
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
