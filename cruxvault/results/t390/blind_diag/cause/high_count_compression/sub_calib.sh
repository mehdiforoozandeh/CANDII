#!/bin/bash
# bash sub_calib.sh fir|nibi : submit the shape-calibration jobs (4 groups of targets)
CL=$1; O=/scratch/mforooz/eicx_blind/cause/high_count_compression; mkdir -p $O/logs
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py'
if [ "$CL" = fir ]; then
  TSV=$O/val_targets.tsv; P=/project/def-maxwl/mforooz/ONION/runs_rcp/eic_val/rcp_combo_w2x_unet_s0/counts; OUT=$O/val; RES="--cpus-per-task=8 --mem=32G"
  T=($(tail -n +2 $TSV | cut -f2 | grep -v C25M26))
  sbatch --parsable --account=def-maxwl --gres=none $RES --time=1:00:00 --job-name=hcc_val3 --output=$O/logs/%x_%j.out \
    --wrap="$ENV; python $O/calib_curve.py $TSV /project/def-maxwl/mforooz/ONION/runs_rcp/eic_val/val3/out/counts $OUT C25M26"
else
  TSV=$O/blind_targets.tsv; P=/scratch/mforooz/eicx_blind/tv_blindavg/counts; OUT=$O/blind; RES="--cpus-per-task=2 --mem=32G"
  T=($(tail -n +2 $TSV | cut -f2))
fi
n=${#T[@]}; q=$(( (n + 3) / 4 ))
for i in 0 1 2 3; do
  S="${T[@]:$((i*q)):$q}"
  sbatch --parsable --account=def-maxwl --gres=none $RES --time=2:00:00 --job-name=hcc_$CL$i --output=$O/logs/%x_%j.out \
    --wrap="$ENV; python $O/calib_curve.py $TSV $P $OUT $S"
done
