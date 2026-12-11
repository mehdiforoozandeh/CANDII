#!/bin/bash
# t406 E6: train the final EIC model on Fir: the t401 extended-counts recipe (rcp_combo_w2x_unet on
# eic_v1_3, kit RCP9, same train.sh line as slurm/t401/submit.sh on origin/implementation/t401-retrain-
# extended-counts) with the validation tracks joined to the training set. Seeds 0, 1, 2.
# The only config change: train_on_validation + final_model (tools/minicandi/configs/t406/
# final_combo_w2x_ext_trainval.json). A 1-job pre-flight (tools/t406/final_smoke.py) gates training.
# Run from the repo root on the Mac:
#   bash slurm/t406/final_train.sh        (DRY_RUN=1 prints the sbatch lines)
# Never resubmits: an existing $RUNS/jobs.tsv stops it. Job ids go to $RUNS/jobs.tsv.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/RCP9
T13=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
BASE_RUN=/project/def-maxwl/mforooz/ONION/runs_t401/rcp_combo_w2x_unet_ext
BASE_CFG=/project/def-maxwl/mforooz/onion_kit/T401/tools/minicandi/configs/recipe/t401/combo_w2x_ext.json
RUNS=/project/def-maxwl/mforooz/ONION/runs_t406_final/combo_w2x_ext_trainval
CFG=$RUNS/config/final_combo_w2x_ext_trainval.json
LOGS=$RUNS/logs
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
COMMON="--account=def-maxwl --parsable --exclude=$EXCL --nice=100 --gres=none --export=ALL"

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
if remote "test -e $RUNS/jobs.tsv"; then echo "$RUNS/jobs.tsv exists: already submitted; never resubmit" >&2; exit 1; fi

SMOKE="sbatch $COMMON --job-name=t406_e6_smoke --time=1:00:00 --cpus-per-task=2 --mem=8000M --output=$LOGS/%x_%j.out $KIT/slurm/onion_kit/run.sh $KIT $RUNS/code/final_smoke.py --kit $KIT --base-config $BASE_CFG --final-config $CFG --tables $T13 --base-run $BASE_RUN/seed0 --out $RUNS/smoke.json"
train_line() {  # train_line <seed> <smoke job id>
  echo "sbatch $COMMON --job-name=t406_e6_s$1 --time=16:00:00 --cpus-per-task=12 --mem=48000M --dependency=afterok:$2 --kill-on-invalid-dep=yes --output=$RUNS/seed$1/train_%j.out $KIT/slurm/minicandi/train.sh $KIT $CFG $T13 $1 $RUNS/seed$1 cpu"
}
if [ "${DRY_RUN:-0}" = 1 ]; then printf 'DRY RUN\n  %s\n  %s\n' "$SMOKE" "$(train_line 0 SMOKE_ID)"; exit 0; fi

remote "mkdir -p $RUNS/config $RUNS/code $LOGS $RUNS/seed0 $RUNS/seed1 $RUNS/seed2"
rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/minicandi/configs/t406/final_combo_w2x_ext_trainval.json" "$H:$CFG"
rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/final_smoke.py" "$H:$RUNS/code/final_smoke.py"
SM=$(remote "cd $RUNS && $SMOKE" | cut -d';' -f1)
remote "printf 'smoke\t%s\n' $SM >> $RUNS/jobs.tsv"
for S in 0 1 2; do
  T=$(remote "cd $RUNS && $(train_line $S $SM)" | cut -d';' -f1)
  remote "printf 'train_s%s\t%s\n' $S $T >> $RUNS/jobs.tsv"
done
remote "cat $RUNS/jobs.tsv"
