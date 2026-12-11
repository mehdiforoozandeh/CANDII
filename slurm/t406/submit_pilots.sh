#!/bin/bash
# t406 F4: submit the two config-only retrain arms (long, bin_equal), seed 0, on Fir. Runs ON Fir
# from the frozen per-chunk copy $C (cruxvault/results/t406/retrain_pilots/runall.sh puts it there
# and calls it once, only when that folder's JOBS.txt is absent). Never run deploy.sh.
#
#   bash $C/submit_pilots.sh            # submits; prints one "<key>\t<job id>" line per job
#   DRY_RUN=1 bash $C/submit_pilots.sh  # prints the sbatch lines only
#
# Per arm, four jobs:
#   train    the form of Fir job 7968905: kit RCP9's slurm/minicandi/train.sh, 12 CPUs, 48000M,
#            no GPU, its exclude list; --time 24 h for long (4 x 5 h 12 min = 20.8 h), 16 h for
#            bin_equal. Config $C/configs/combo_w2x_ext_<arm>.json, tables eic_v1_3, seed 0.
#   progress after:train (starts when training starts), sleeps 30 min, then fails unless the run's
#            log.jsonl shows a step >= 50 (train.py logs every 50 steps).
#   predict  afterok:train (long also afterany on bin_equal's array, so at most 12 tasks import
#            torch at once, as D5 chains its two arrays). The D5 / S1 form (job 9056555): kit T399's predict.sh on the sparse
#            eval set, --array=0-24%12, 20 h, 8 CPUs, 32000M.
#   scorewrap afterok:predict. The S1 form (job 9056557): the frozen run_score.sh submit,
#            ROOT=/scratch/mforooz/t406/entry, BOARD=validation, entry <arm>_seed0_sparse.
# No dense prediction.
set -euo pipefail
C=/scratch/mforooz/t406/F4/fir
P=/scratch/mforooz/t406/retrain_pilots
TRAIN_KIT=/project/def-maxwl/mforooz/onion_kit/RCP9
PRED_KIT=/project/def-maxwl/mforooz/onion_kit/T399
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EV=/scratch/mforooz/t406/sparse/evalset_sparse.json
EV_SHA=898c24c06be5e8080ad528085048c3790e81f731ba68fc2996c4b182c1b6bff7
EROOT=/scratch/mforooz/t406/entry
SCORER=/scratch/mforooz/t399/entry/code
COV=/scratch/mforooz/t399/entry/val_cov_ext.tsv
FRAGLEN=/project/def-maxwl/mforooz/ONION/e2/eic_v1_fraglen.tsv
# job 7968905's exclude list (it holds fc10713 and fc10715)
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649
declare -A TIME=([long]=24:00:00 [bin_equal]=16:00:00)

[ "$(sha256sum "$EV" | cut -d' ' -f1)" = "$EV_SHA" ] || { echo "$EV sha256 mismatch" >&2; exit 1; }
TRACKS=$(awk -F'\t' 'NR>1{printf "%s ", $1}' "$C/assignment.tsv")
[ "$(wc -w <<< "$TRACKS")" = 43 ] || { echo "assignment.tsv does not list 43 tracks" >&2; exit 1; }
mkdir -p "$C/logs" "$P/logs" "$P/runs" "$P/val_pred" "$EROOT"
[ -e "$EROOT/code" ] || ln -s "$SCORER" "$EROOT/code"

sub() {  # sub <sbatch args...> -> job id (or the line, with DRY_RUN=1)
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "sbatch $*" >&2; echo "DRY"; return; fi
  local j; j=$(sbatch --parsable "$@"); echo "${j%%;*}"
}

QPREV=""
for ARM in bin_equal long; do
  CFG=$C/configs/combo_w2x_ext_$ARM.json
  RUN=$P/runs/$ARM/seed0
  PRED=$P/val_pred/${ARM}_seed0_sparse
  ENTRY=$EROOT/${ARM}_seed0_sparse
  test -s "$CFG"
  [ ! -e "$RUN/DONE" ] || { echo "$RUN/DONE exists: not resubmitting" >&2; exit 1; }
  mkdir -p "$RUN"

  T=$(sub --account=def-maxwl --gres=none --export=ALL --job-name=t406_F4_${ARM}_s0 \
    --time=${TIME[$ARM]} --cpus-per-task=12 --mem=48000M --exclude=$EXCL \
    --output=$RUN/train_%j.out \
    $TRAIN_KIT/slurm/minicandi/train.sh $TRAIN_KIT $CFG $TABLES 0 $RUN cpu)
  echo -e "train_$ARM\t$T"

  cat > "$C/progress_$ARM.sh" <<EOF
#!/bin/bash
sleep 1800
s=\$(grep -o '"step": [0-9]*' $RUN/log.jsonl 2>/dev/null | tail -1 | grep -o '[0-9]*\$' || true)
echo "PROGRESS $ARM step=\$s \$(date -u)"
[ "\${s:-0}" -ge 50 ]
EOF
  G=$(sub --account=def-maxwl --gres=none --job-name=t406_F4_${ARM}_progress \
    --dependency=after:$T --time=00:40:00 --cpus-per-task=1 --mem=1000M --exclude=$EXCL \
    --output=$C/logs/%x_%j.out $C/progress_$ARM.sh)
  echo -e "progress_$ARM\t$G"

  Q=$(sub --account=def-maxwl --gres=none --job-name=t406_F4_${ARM}_sparse \
    --dependency=afterok:$T${QPREV:+,afterany:$QPREV} --kill-on-invalid-dep=yes --time=20:00:00 --cpus-per-task=8 \
    --mem=32000M --exclude=fc10713,fc10715 --output=$P/logs/%x_%A_%a.out --array=0-24%12 \
    $PRED_KIT/slurm/minicandi/predict.sh $PRED_KIT $RUN $TABLES $EV val $PRED cpu \
    --fraglen-table $FRAGLEN)
  echo -e "predict_$ARM\t$Q"
  QPREV=$Q

  cat > "$C/score_wrapper_$ARM.sh" <<EOF
#!/bin/bash
set -euo pipefail
test -f $PRED/DONE
ROOT=$EROOT BOARD=validation bash $SCORER/tools/t399/run_score.sh submit $PRED $COV $ENTRY $TRACKS
EOF
  W=$(sub --account=def-maxwl --gres=none --job-name=t406_F4_${ARM}_scorewrap \
    --dependency=afterok:$Q --kill-on-invalid-dep=yes --time=00:15:00 --cpus-per-task=1 \
    --mem=2000M --exclude=fc10713,fc10715 --output=$C/logs/%x_%j.out $C/score_wrapper_$ARM.sh)
  echo -e "scorewrap_$ARM\t$W"
done
