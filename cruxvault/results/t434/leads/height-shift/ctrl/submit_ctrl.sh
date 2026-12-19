#!/bin/bash
# Control retrain of the unchanged configuration, seed 0, with a current kit: the whole chain.
# Section 3 of DIAGNOSIS.md. Run from the laptop, from this lead's worktree:
#
#   bash cruxvault/results/t434/leads/height-shift/ctrl/submit_ctrl.sh      (DRY_RUN=1 prints only)
#
# Three jobs, chained with sbatch dependencies:
#   t434_ctrl_train_s0   12 CPUs, 8:00:00, 48000M    96.00 CPU-h reserved
#   t434_ctrl_core_s0    array 0-7, 2 CPUs, 1:45:00   28.00 CPU-h reserved   afterok the training
#   t434_ctrl_fam        4 CPUs, 0:50:00, 16000M       3.33 CPU-h reserved   afterok the prediction
# Total 127.33 CPU-h reserved, under the approved reservation of 128.
#
# No resume job is submitted: a resume would push the reservation past 128. If the training hits
# its time limit, report it instead of resubmitting.
set -euo pipefail
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/T434C30
O=/project/def-maxwl/mforooz/ONION
TABLES=$O/tables/eic_v1_3
CFG=$KIT/tools/minicandi/configs/t434/base_mm_nd_trainonly.json
W=/scratch/mforooz/t434/leads/height-shift/ctrl
RUN=$W/runs/base_mm_nd_trainonly_ctrl/seed0
SRC=/scratch/mforooz/t434/leads/xcell-embed/code/targets.tsv
EXCL=fc30603,fc30567,fc30607,fc30556,fc30557,fc30606,fc30625
COMMON="--account=def-maxwl --parsable --gres=none --export=ALL --exclude=$EXCL"
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../../.." && pwd)
JOBS=$HERE/../JOBS.tsv
PY=(env PYTHONPATH="$REPO/src:$REPO" /Users/mforooz/miniforge3/envs/candii/bin/python)
DRY=${DRY_RUN:-0}

remote() {
  local rc=0
  ssh -o BatchMode=yes -o ServerAliveInterval=60 "$H" "$1" || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Ask the PI to run 'hpc up $H'." >&2; exit 69
  fi
  return "$rc"
}
recorded() { [ -f "$JOBS" ] && awk -F'\t' -v n="$1" 'NR>1 && $1==n{f=1} END{exit !f}' "$JOBS"; }
record() {
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$H" "$2" "$3" "$4" "$5" "$6" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
}
submit() {   # submit <name> <array|-> <cpus> <mem> <time> <cap> <dep> <output> <command...>
  local name=$1 arr=$2 cpus=$3 mem=$4 tl=$5 cap=$6 dep=$7 out=$8; shift 8
  if recorded "$name"; then echo "refused: $name is already in $JOBS" >&2; exit 1; fi
  local a=""; [ "$arr" != - ] && a="--array=$arr"
  local line="sbatch $COMMON --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl $dep --output=$out $*"
  if [ "$DRY" = 1 ]; then
    echo "DRY gate --add $cap" >&2; echo "DRY $line" >&2; echo "$name DRYID_$name"; return 0
  fi
  (cd "$REPO" && "${PY[@]}" -m tools.t434.budget gate --add "$cap") >&2 \
    || { echo "budget gate refused $name (+$cap CPU-h); nothing more submitted" >&2; exit 1; }
  local id
  id=$(remote "cd $W && $line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || { echo "$name: sbatch gave '$id'" >&2; exit 1; }
  record "$name" "$id" "$arr" "$cpus" "$tl" "$cap"
  echo "$name $id"
}

remote "test -e $CFG && test -d $TABLES && test -s $SRC && test -s /scratch/mforooz/t434/aux/eic_v1_3_nd_average.h5" \
  || { echo "the kit config, the tables, the targets file or the Average is missing" >&2; exit 2; }
if [ "$DRY" != 1 ]; then
  remote "mkdir -p $W/code $W/logs $RUN $W/cores && cp -n $SRC $W/code/targets.tsv"
  rsync -a -e 'ssh -o BatchMode=yes' "$HERE/predict_job.sh" "$HERE/fam_job.sh" \
    "$HERE/fam_ctrl.py" "$HERE/analyze_ctrl.py" "$H:$W/code/"
  remote "chmod +x $W/code/predict_job.sh $W/code/fam_job.sh"
fi

TR=$(submit t434_ctrl_train_s0 - 12 48000M 8:00:00 96.00 "" "$RUN/train_%j.out" \
  "$KIT/slurm/minicandi/train.sh $KIT $CFG $TABLES 0 $RUN cpu")
echo "$TR"
TRID=${TR##* }
CO=$(submit t434_ctrl_core_s0 0-7%8 2 8000M 1:45:00 28.00 \
  "--dependency=afterok:$TRID --kill-on-invalid-dep=yes" "$W/logs/%x_%A_%a.out" \
  "$W/code/predict_job.sh")
echo "$CO"
COID=${CO##* }
FA=$(submit t434_ctrl_fam - 4 16000M 0:50:00 3.33 \
  "--dependency=afterok:$COID --kill-on-invalid-dep=yes" "$W/logs/%x_%j.out" \
  "$W/code/fam_job.sh")
echo "$FA"
