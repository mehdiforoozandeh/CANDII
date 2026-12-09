#!/bin/bash
# t409 first pass on Fir (PI, 2026-12-08): for the control and the four cross-cell arms, fine-tune
# from t401 seed 0 (40,000 windows), predict the 43 targets of the eic_v1_3_2 sparse and dense
# validation sets on chr1, chr8 and chr21 under the EIC-fair protocol (tools/t406/fair_protocol.py:
# class-typical C', 50 M depth, predicted control, class-median d), then score both with
# tools/t409/score3.py score-fair.
#   TRAIN_TIME=hh:mm:ss PRED_TIME=hh:mm:ss bash $KIT/slurm/t409/submit_first_pass.sh
# The times come from the 400-window smokes (submit_smoke.sh). Prediction arrays run one after
# another (afterany) so at most 12 torch imports share the /project venv. Appends to JOBS.tsv;
# refuses to run twice. CORR_JOB=<id> chains every fine-tune afterok on a still-running
# correlation-table job, in place of requiring the table to exist already.
set -euo pipefail
: "${TRAIN_TIME:?set TRAIN_TIME from the smokes}" "${PRED_TIME:?set PRED_TIME}"
KIT=/project/def-maxwl/mforooz/onion_kit/T409
R=/scratch/mforooz/t409
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2
EVS=/scratch/mforooz/t406/sparse_v132/evalset_sparse.json
EVD=/project/def-maxwl/mforooz/ONION/eval/eic_v1_3_2/evalset.json
CACHE=/scratch/mforooz/t406/entry/val_t401_seed0_sparse/score_cache/validation
INDEX=$KIT/cruxvault/results/t406/tracks.tsv
EXCL=fc10713,fc10715,fc30238,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649
ARMS=(control early_emp early_onto mid_emp mid_onto)
grep -q '^train_control' "$R/JOBS.tsv" && { echo "first pass already submitted; never resubmit" >&2; exit 2; }
NEED=("$EVS" "$EVD" "$CACHE/truth"); [ -n "${CORR_JOB:-}" ] || NEED+=("$R/neighbors/corr_eic_v1_3_2.tsv")
for p in "${NEED[@]}"; do
  [ -e "$p" ] || { echo "missing $p" >&2; exit 2; }
done
for A in "${ARMS[@]}"; do
  H=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['average_h5'])" $KIT/tools/minicandi/configs/t409/$A.json)
  [ -e "$H" ] || { echo "config $A: average_h5 $H missing" >&2; exit 2; }
done
TRACKS=$(awk -F'\t' 'NR>1{printf "%s ", $1}' $KIT/cruxvault/results/t406/sparse/assignment.tsv)
[ "$(wc -w <<< "$TRACKS")" = 43 ] || { echo "assignment.tsv does not list 43 tracks" >&2; exit 2; }
cd "$R"
sb() { local name=$1; shift; local id
       id=$(sbatch --account=def-maxwl --parsable --gres=none --export=ALL "$@"); id=${id%%;*}
       printf '%s\t%s\n' "$name" "$id" >> "$R/JOBS.tsv"; echo "$id"; }

cat > "$R/score_job.sh" <<EOF
#!/bin/bash
# t409 fair-protocol scoring of one arm on chr1, chr8, chr21 (sparse and dense sets)
set -euo pipefail
set +eu; source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; set -eu
export PYTHONUNBUFFERED=1 EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages \$SLURM_TMPDIR/venv
source \$SLURM_TMPDIR/venv/bin/activate
pip install -q --no-index h5py
ARM=\$1
cd $KIT
for S in sparse dense; do
  EV=$EVS; [ "\$S" = dense ] && EV=$EVD
  P=$R/pred/\$ARM/\$S
  python3 tools/t406/fair_protocol.py cov --tables $TABLES --stats-tables $TABLES --evalset \$EV \\
    --split val --pred \$P --out \$P/cov.tsv
  python -m tools.t409.score3 score-fair --pred \$P --cov \$P/cov.tsv --cache $CACHE \\
    --tracks $TRACKS --out $R/scores/\$ARM/\$S.tsv
done
EOF
chmod +x "$R/score_job.sh"
mkdir -p "$R/scores" "$R/runs" "$R/pred" "$R/logs"

PREV=""
for ARM in "${ARMS[@]}"; do
  RUN=$R/runs/$ARM/seed0; mkdir -p "$RUN"
  T=$(sb train_$ARM --job-name=t409_$ARM --time=$TRAIN_TIME --cpus-per-task=12 --mem=48000M \
    --exclude=$EXCL --output=$RUN/train_%j.out \
    ${CORR_JOB:+--dependency=afterok:$CORR_JOB --kill-on-invalid-dep=yes} \
    $KIT/slurm/minicandi/train.sh $KIT $KIT/tools/minicandi/configs/t409/$ARM.json $TABLES 0 $RUN cpu)
  PIDS=()
  for S in sparse dense; do
    EV=$EVS; [ "$S" = dense ] && EV=$EVD
    OUT=$R/pred/$ARM/$S; mkdir -p "$OUT"
    # tools/t406/fair_protocol.py predict, one target per task (43 targets, tracks sorted)
    P=$(sb predict_${ARM}_$S --job-name=t409_${ARM}_$S --time=$PRED_TIME --cpus-per-task=8 \
      --mem=32000M --exclude=$EXCL --array=0-42%12 \
      --dependency=afterok:$T${PREV:+,afterany:$PREV} --kill-on-invalid-dep=yes \
      --output=$R/logs/%x_%A_%a.out \
      $KIT/slurm/t406/submit_fair_val.sh predict $KIT $KIT --run $RUN --tables $TABLES \
      --stats-tables $TABLES --evalset $EV --split val --out $OUT --chroms chr1,chr8,chr21)
    PREV=$P; PIDS+=("$P")
  done
  mkdir -p "$R/scores/$ARM"
  sb score_$ARM --job-name=t409_score_$ARM --time=02:00:00 --cpus-per-task=2 --mem=16000M \
    --exclude=$EXCL --dependency=afterok:${PIDS[0]}:${PIDS[1]} --kill-on-invalid-dep=yes \
    --output=$R/logs/%x_%j.out "$R/score_job.sh" $ARM > /dev/null
done
tail -n $(( ${#ARMS[@]} * 4 )) "$R/JOBS.tsv"
