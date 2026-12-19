#!/bin/bash
# Submit the jobs of the staged DNA encoder lead on Fir, from this folder (laptop).
#   bash submit.sh code     copy this folder's scripts to the scratch folder (no job)
#   bash submit.sh smoke    one job, 12 CPUs, 40 min (8.0 CPU-h)
#   bash submit.sh full     train (12 CPUs, TRAIN_H) -> the same command again, which resumes from
#                           the last checkpoint or exits at once when the run is done (12 CPUs,
#                           RESUME_H) -> core predictions on chr8 and chr21 for the 43 validation
#                           targets (2 CPUs, PRED_MIN a task) -> score_v.py (4 tasks)
# Every job is recorded in JOBS.tsv before the next one is submitted; a name already there is
# refused. The cap of this lead is 180 CPU-h of reserved time.
set -euo pipefail
cd "$(dirname "$0")"
W=/scratch/mforooz/t434/leads/dna-encoder
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30558,fc30132,fc30606,fc30625
C="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL"
sub() {  # name array cpus time cap <sbatch args and command>
  local name=$1 arr=$2 cpus=$3 tl=$4 cap=$5; shift 5
  if awk -F'\t' -v k="$name" 'NR>1 && $1==k{f=1} END{exit !f}' JOBS.tsv; then
    echo "refused: $name is already in JOBS.tsv" >&2; exit 1; fi
  local a="" out="$W/logs/%x_%j.out"
  [ -n "$arr" ] && { a="--array=$arr"; out="$W/logs/%x_%A_%a.out"; }
  local j
  j=$(ssh -o BatchMode=yes fir "cd $W && $C --job-name=$name $a --cpus-per-task=$cpus --time=$tl --output=$out $*" 2>/dev/null | tail -1 | cut -d';' -f1)
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$j" "$arr" "$cpus" "$tl" "$cap" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> JOBS.tsv
  echo "$name $j" >&2
  echo "$j"
}
code() {
  ssh -o BatchMode=yes fir "mkdir -p $W/code $W/logs $W/cores $W/score $W/runs" 2>/dev/null
  rsync -a -e 'ssh -o BatchMode=yes' job.sh time_step.py smoke_check.py score_v.py targets.tsv \
    config_dna_encoder.json "fir:$W/code/"
}
D="--kill-on-invalid-dep=yes --dependency"
case "${1:?code|smoke|full}" in
  code) code ;;
  smoke)
    code
    C="env SMOKE_TASK=18 $C"
    sub t434_dna-encoder_smoke "" 12 0:40:00 8.0 --mem=48000M $W/code/job.sh smoke > /dev/null ;;
  full)
    : "${TRAIN_H:?hours of the first training job}" "${RESUME_H:?hours of the resume job}" "${PRED_MIN:?minutes of a prediction task}"
    code
    cap() { python3 -c "print(round($1, 1))"; }
    TR=$(sub t434_dna-encoder_train_s0 "" 12 "$TRAIN_H:00:00" "$(cap "12*$TRAIN_H")" --mem=48000M $W/code/job.sh train)
    RS=$(sub t434_dna-encoder_train_s0_resume "" 12 "$RESUME_H:00:00" "$(cap "12*$RESUME_H")" --mem=48000M $D=afterany:$TR $W/code/job.sh train)
    PR=$(sub t434_dna-encoder_predict "0-42%12" 2 "0:$PRED_MIN:00" "$(cap "43*2*$PRED_MIN/60")" --mem=8000M $D=afterok:$RS $W/code/job.sh predict)
    sub t434_dna-encoder_score "0-3" 2 0:25:00 3.3 --mem=8000M --dependency=afterany:$PR $W/code/job.sh score > /dev/null ;;
  rerun)   # the two prediction tasks that hit the 22-minute limit, then their scoring task
    C="$C,fc30556,fc30557"
    PR=$(sub t434_dna-encoder_predict_rerun "34,39" 2 0:45:00 3.0 --mem=8000M $W/code/job.sh predict)
    sub t434_dna-encoder_score_rerun "3" 2 0:25:00 0.8 --mem=8000M --dependency=afterany:$PR $W/code/job.sh score > /dev/null ;;
  *) echo "code, smoke or full" >&2; exit 2 ;;
esac
