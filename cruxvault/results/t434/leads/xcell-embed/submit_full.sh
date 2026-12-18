#!/bin/bash
# Submit the full chain of the cell-type embedding probe on Fir, once, from this folder (laptop).
#   bash submit_full.sh
# train (12 CPUs, 8 h) -> derive the unknown-row copy -> core predictions on chr8 and chr21 for the
# 43 validation targets with the own row and with the unknown row -> score_v.py.
# Every job is recorded in JOBS.tsv; a name already there is refused. Reserved: 96 + 0.3 + 31.5 +
# 31.5 + 2.7 = 162.0 CPU-h (with the two smoke jobs 168.4 of the cap of 175).
set -euo pipefail
cd "$(dirname "$0")"
W=/scratch/mforooz/t434/leads/xcell-embed
KIT=/project/def-maxwl/mforooz/onion_kit/T434LXCELLEMBED
T13=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
RUN=$W/runs/base_mm_nd_cellemb/seed0
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30558,fc30132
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
ssh -o BatchMode=yes fir "mkdir -p $RUN $W/cores $W/score" 2>/dev/null
D="--kill-on-invalid-dep=yes --dependency"
TR=$(sub t434_xcell-embed_train_s0 "" 12 8:00:00 96.0 --mem=48000M --output=$RUN/train_%j.out \
  $KIT/slurm/minicandi/train.sh $KIT $W/code/config_cell_embedding.json $T13 0 $RUN cpu)
DV=$(sub t434_xcell-embed_derive "" 2 0:10:00 0.3 --mem=8000M $D=afterok:$TR $W/code/job.sh derive)
PO=$(sub t434_xcell-embed_predict_own "0-42%12" 2 0:22:00 31.5 --mem=8000M $D=afterok:$TR $W/code/job.sh predict own)
PU=$(sub t434_xcell-embed_predict_unknown "0-42%12" 2 0:22:00 31.5 --mem=8000M $D=afterok:$DV $W/code/job.sh predict unknown)
sub t434_xcell-embed_score "0-3" 2 0:20:00 2.7 --mem=8000M --dependency=afterany:$PO:$PU $W/code/job.sh score > /dev/null
