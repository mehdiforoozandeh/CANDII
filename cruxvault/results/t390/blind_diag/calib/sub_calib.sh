#!/bin/bash
# Calibration-map arms (t390 issue 72). Light CPU jobs, account def-maxwl, 2 CPUs (Fir: 4000 MB/core).
#   Nibi: bash sub_calib.sh apply <arm> <src raw dir> <cov.tsv> <out> <maps.tsv or -> <exp> [<exp> ...]
#         (one job per experiment; arm avgq | self | valiso; see calib_apply.py)
#   Nibi: bash sub_calib.sh prov <exp> [<exp> ...]        Average provenance check (avg_provenance.py)
#   Fir:  bash sub_calib.sh valhist <exp> [<exp> ...]     validation histograms, one job for the list
#   any:  bash sub_calib.sh post <out> [dependency ids]   score_entry.py collect, then board_stats.py
set -euo pipefail
D=/scratch/mforooz/eicx_blind/diag2/calib
case $(hostname -f) in *fir*) CL=fir; CODE=/scratch/mforooz/eicx/entry/code ;;
                       *) CL=nibi; CODE=/scratch/mforooz/eicx_blind/entry_atac/code ;; esac
ENV="source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2 EIC_CLUSTER=$CL; virtualenv -q --no-download --system-site-packages \$SLURM_TMPDIR/venv; source \$SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py"
sub() {   # sub <logdir> <name> <cpus> <mem> <time> <dep or ""> <command>
  local lo=$1 name=$2 cpus=$3 mem=$4 time=$5 dep=$6; shift 6
  local d=(); [ -n "$dep" ] && d=(--dependency=afterany:$dep)
  mkdir -p "$lo"
  sbatch --parsable --account=def-maxwl --gres=none --job-name="$name" --cpus-per-task=$cpus \
    --mem="$mem" --time="$time" --output="$lo/%x_%j.out" "${d[@]}" --wrap="$ENV; set -euo pipefail; $*"
}
case "$1" in
apply)
  ARM=$2 SRC=$3 COV=$4 OUT=$5 MAPS=$6; shift 6
  mkdir -p "$OUT"; [ -f "$OUT/covariates.tsv" ] || cp "$COV" "$OUT/covariates.tsv"
  for T in "$@"; do
    J=$(sub "$OUT/logs" calib_${ARM}_$T 2 48G 3:00:00 "" "python $D/calib_apply.py $ARM $CODE $SRC $OUT/covariates.tsv $OUT $T $MAPS")
    echo "$T $J" | tee -a "$OUT/JOBS.txt"
  done ;;
prov)
  shift; sub "$D/logs" calib_avgprov 2 16G 1:00:00 "" "python $D/avg_provenance.py $CODE $D/avg_provenance.tsv $*" ;;
valhist)
  shift; sub "$D/logs" calib_valhist 6 24G 3:00:00 "" "python $D/calib_valfit.py hist $CODE $D $*" ;;
post)
  OUT=$2
  sub "$OUT/logs" calib_post 2 32G 3:00:00 "${3:-}" "python $CODE/tools/eic_entry/score_entry.py collect --out $OUT && python /scratch/mforooz/eicx_blind/board_stats.py $CODE $OUT" ;;
esac
