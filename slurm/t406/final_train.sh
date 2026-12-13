#!/bin/bash
# t406 E6: train the final EIC model on Fir: the t401 extended-counts recipe (rcp_combo_w2x_unet on
# eic_v1_3, kit RCP9, same train.sh line as slurm/t401/submit.sh on origin/implementation/t401-retrain-
# extended-counts) with the validation tracks joined to the training set. Seeds 0, 1, 2.
# The only config change: train_on_validation + final_model (tools/minicandi/configs/t406/
# final_combo_w2x_ext_trainval.json), and its average_h5: the train+val Average built by
# tools/t406/final_average.py build (the kit's build_average_h5 under the final config). Chain:
# avgbuild -> pre-flight (tools/t406/final_smoke.py) -> 3 training jobs, each afterok.
# Round 1 (runs dir without _r2; smoke 9904239 failed on the train-only Average) is never resubmitted.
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
RUNS=/project/def-maxwl/mforooz/ONION/runs_t406_final/combo_w2x_ext_trainval_r2
E=/scratch/mforooz/t406/E6
AVG=$E/aux/eic_v1_3_trainval_average.h5
# The blind Average: the same build minus the 11 summed ids that the blind tables (Nibi) do not count as
# a training base view under the final config (role check 30092136, cruxvault/results/t406/final/
# rolecheck_nibi_final_avg_vs_final_blind.tsv): 10 DNase-seq single-end views and one H3K9ac br1 view.
# Built on Fir (Nibi lacks 2,621 of the 2,662 train+val counts files); moved to Nibi by Globus by a person.
BAVG=$E/aux/eic_v1_3_trainval_blind_average.h5
DROP=ENCSR000ENI.pooled.uniform.se,ENCSR000EQB.pooled.uniform.se,ENCSR000FEK.pooled.uniform.se,ENCSR083STA.pooled.uniform.se,ENCSR184LMY.pooled.uniform.se,ENCSR237WJY.pooled.uniform.se,ENCSR489NAM.pooled.uniform.se,ENCSR620QNS.pooled.uniform.se,ENCSR620WAR.pooled.uniform.se,ENCSR731QLJ.pooled.uniform.se,ENCSR521AIV.br1.uniform.base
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

AVGB="sbatch $COMMON --job-name=t406_e6_avgbuild --time=3:00:00 --cpus-per-task=2 --mem=16000M --output=$LOGS/%x_%j.out $E/final_job.sh avgtool $E/code $KIT 'build --tables $T13 --config $CFG --out $AVG' 'digest --average $AVG --out $AVG.digest.json'"
BAVGB="sbatch $COMMON --job-name=t406_e6_blindavg --time=3:00:00 --cpus-per-task=2 --mem=16000M --output=$LOGS/%x_%j.out $E/final_job.sh avgtool $E/code $KIT 'build --tables $T13 --config $CFG --out $BAVG --drop $DROP' 'digest --average $BAVG --out $BAVG.digest.json'"
smoke_line() {  # smoke_line <avgbuild job id>
  echo "sbatch $COMMON --dependency=afterok:$1 --kill-on-invalid-dep=yes --job-name=t406_e6_smoke --time=1:00:00 --cpus-per-task=2 --mem=8000M --output=$LOGS/%x_%j.out $KIT/slurm/onion_kit/run.sh $KIT $RUNS/code/final_smoke.py --kit $KIT --base-config $BASE_CFG --final-config $CFG --tables $T13 --base-run $BASE_RUN/seed0 --out $RUNS/smoke.json"
}
train_line() {  # train_line <seed> <smoke job id>
  echo "sbatch $COMMON --job-name=t406_e6_s$1 --time=16:00:00 --cpus-per-task=12 --mem=48000M --dependency=afterok:$2 --kill-on-invalid-dep=yes --output=$RUNS/seed$1/train_%j.out $KIT/slurm/minicandi/train.sh $KIT $CFG $T13 $1 $RUNS/seed$1 cpu"
}
if [ -n "${RETRY:-}" ] && [ "${DRY_RUN:-0}" != 1 ]; then
  # Retry 1 (foreman 2026-12-11): smoke 9905871 failed only on the C02 control (now an allow-list of one
  # in final_smoke.py); trains 9905872/9905873/9905875 were cancelled. The built Averages are reused.
  # Retry 2: smoke 9917349 failed on a name clash in final_smoke.py (loop variable `a` shadowed the
  # parsed args); trains 9917350/9917351/9917352 were cancelled. RETRY=<n> keys the jobs.tsv lines.
  remote "grep -q '^smoke_retry$RETRY' $RUNS/jobs.tsv" && { echo "retry $RETRY already submitted; never resubmit" >&2; exit 1; }
  st=$(remote "sacct -j \$(awk '\$1==\"avgbuild\"{print \$2}' $RUNS/jobs.tsv) -X -n -o State" | tr -d ' ')
  [ "$st" = COMPLETED ] || { echo "avgbuild is $st, not COMPLETED" >&2; exit 1; }
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/final_smoke.py" "$H:$RUNS/code/final_smoke.py"
  remote "test -e $RUNS/smoke.json && mv $RUNS/smoke.json $RUNS/smoke_before_retry$RETRY.json" || true
  SM=$(remote "cd $RUNS && $(smoke_line $(remote "awk '\$1==\"avgbuild\"{print \$2}' $RUNS/jobs.tsv") | sed 's/--dependency=afterok:[0-9]* --kill-on-invalid-dep=yes //')" | cut -d';' -f1)
  remote "printf 'smoke_retry$RETRY\t%s\n' $SM >> $RUNS/jobs.tsv"
  for S in 0 1 2; do
    T=$(remote "cd $RUNS && $(train_line $S $SM)" | cut -d';' -f1)
    remote "printf 'train_s%s_retry$RETRY\t%s\n' $S $T >> $RUNS/jobs.tsv"
  done
  remote "cat $RUNS/jobs.tsv"; exit 0
fi
if remote "test -e $RUNS/jobs.tsv"; then echo "$RUNS/jobs.tsv exists: already submitted; never resubmit" >&2; exit 1; fi
if [ "${DRY_RUN:-0}" = 1 ]; then printf 'DRY RUN\n  %s\n  %s\n  %s\n' "$AVGB" "$(smoke_line AVG_ID)" "$(train_line 0 SMOKE_ID)"; exit 0; fi

remote "mkdir -p $RUNS/config $RUNS/code $LOGS $RUNS/seed0 $RUNS/seed1 $RUNS/seed2"
rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/minicandi/configs/t406/final_combo_w2x_ext_trainval.json" "$H:$CFG"
rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/final_smoke.py" "$H:$RUNS/code/final_smoke.py"
remote "mkdir -p $E/code/tools/t406 $E/aux"
rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$E/code/tools/t406/"
rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/final_job.sh" "$H:$E/final_job.sh"
remote "test -e $AVG -o -e $BAVG" && { echo "$AVG exists: never rebuild over it" >&2; exit 1; }
AB=$(remote "cd $RUNS && $AVGB" | cut -d';' -f1)
remote "printf 'avgbuild\t%s\n' $AB >> $RUNS/jobs.tsv"
BB=$(remote "cd $RUNS && $BAVGB" | cut -d';' -f1)
remote "printf 'blindavg\t%s\n' $BB >> $RUNS/jobs.tsv"
SM=$(remote "cd $RUNS && $(smoke_line $AB)" | cut -d';' -f1)
remote "printf 'smoke\t%s\n' $SM >> $RUNS/jobs.tsv"
for S in 0 1 2; do
  T=$(remote "cd $RUNS && $(train_line $S $SM)" | cut -d';' -f1)
  remote "printf 'train_s%s\t%s\n' $S $T >> $RUNS/jobs.tsv"
done
remote "cat $RUNS/jobs.tsv"
