#!/bin/bash
# t434 dna-encoder part 2: one PAIR of arms at the full final recipe
# (tools/minicandi/configs/t434/final_mm_nd_trainonly.json, every key kept, 160,000 windows, every
# training chromosome, halves on). Two L40S GPUs on one node: arm A on GPU 0, arm B on GPU 1, one
# process per seed. Then the evalkit score of each seed. Exploration only.
#   sbatch -p cs-gpu-research -J dnF_<pair> -o $E/logs/%x-%j.out dna_full_solar.sh "<seeds>" <tagA> '<json A>' <tagB> '<json B>'
# Staging: the training files of the complete dataset copy (counts.h5, pr1.h5, pr2.h5 of every row
# with in_eic = train; 168 GB), the train-only Average (8.4 GB), the measurement-model track table
# and the genome folder are copied to /dev/shm/mfa76_dn_<job id> and removed by a trap on EXIT.
# No validation or blind file is staged. Read from the project file system, the same training ran
# at about 5 windows per second per process (sister line, jobs 533590 to 533597).
# Rerun-safe: a requeued job stages again, each training resumes from its checkpoint (train.py),
# and a finished score (ek/<tag>_s<k>.json.done) is skipped.
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:l40s:2
#SBATCH --cpus-per-task=72
#SBATCH --mem=320G
#SBATCH --time=0-08:00
#SBATCH --requeue
set -uo pipefail
E=/project/compbio-lab/mfa76/explore/dna
D=/project/compbio-lab/mfa76/t434_iter                          # read only
SRC=/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34/root      # read only (the complete copy)
KIT=/project/compbio-lab/mfa76/explore/evalkit                  # read only
SEEDS=${1:?seeds}; TAGA=${2:?tagA}; SETA=${3:?jsonA}; TAGB=${4:?tagB}; SETB=${5:?jsonB}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
JID=${SLURM_JOB_ID:-$$}; S=/dev/shm/mfa76_dn_$JID
# L: a link to $S whose name does not change when the job is requeued. The tables and the run
# config name L, so a resume sees the same tables (train.py refuses a resume on changed tables).
L=/tmp/mfa76_dnF_${TAGA}__${TAGB}
echo "=== $(hostname) $(date) job $JID seeds $SEEDS A $TAGA $SETA B $TAGB $SETB"; nvidia-smi -L || true
trap 'rm -rf $S; rm -f $L' EXIT; trap 'exit 143' TERM INT
for d in /dev/shm/mfa76_dn_*; do [ -d "$d" ] || continue; j=${d##*_}
  [ "$j" = "$JID" ] || [ -n "$(squeue -h -j $j -t RUNNING -o %i 2>/dev/null)" ] || rm -rf "$d"; done
T00=$(date +%s); rm -rf $S; mkdir -p $S/pt/tables/eic $S/root; rm -f $L; ln -s $S $L || exit 3
TBS=$D/pt_full/tables/eic
# the list of files to stage: relative to $SRC
$PY - "$TBS/measurements.tsv" "$SRC" > $S/files.txt <<'EOF' || { echo "list failed"; exit 3; }
import csv, os, sys
tab, src = sys.argv[1], sys.argv[2]
for r in csv.DictReader(open(tab), delimiter="\t"):
    if r["in_eic"] != "train":
        continue
    d = os.path.dirname(r["counts_path"][3:])
    assert d.startswith(src + "/"), d
    for f in ("counts.h5", "pr1.h5", "pr2.h5"):
        if os.path.isfile(os.path.join(d, f)):
            print(os.path.relpath(os.path.join(d, f), src))
print("scratch/mforooz/t434/aux/eic_v1_7_acc34of34_nd_average.h5")
print("scratch/mforooz/t434/final/runs/mm_tracks_eic_v1_7_acc34of34_nd.tsv")
EOF
( cd $S/root && xargs -a $S/files.txt -n 200 dirname | sort -u | xargs mkdir -p ) || { echo "mkdir failed"; exit 3; }
# directories exist before the parallel copy (cp --parents races on mkdir)
( cd $SRC && xargs -a $S/files.txt -P 24 -I{} cp -L {} $S/root/{} ) || { echo "staging failed"; exit 3; }
cp -rL $D/pt_full/genome $D/pt_full/eval $S/pt/ || { echo "staging failed"; exit 3; }
for f in $TBS/*; do [ -f "$f" ] && sed "s#$SRC#$L/root#g" "$f" > $S/pt/tables/eic/$(basename $f); done
NF=$(wc -l < $S/files.txt); NS_=$(find $S/root -type f | wc -l)
echo "=== staged $(date) stage_seconds $(($(date +%s) - T00)) $(du -sh $S | cut -f1) files $NS_ of $NF"
[ "$NS_" = "$NF" ] || { echo "staging incomplete"; exit 3; }
R=$L/root/scratch/mforooz; TB=$L/pt/tables/eic
CODE=${CODE:-$E/code}   # env CODE: another code tree (read only), e.g. the sister line's tree with its CRPS term
echo "=== code $CODE"
cd $CODE
export PYTHONPATH=$CODE/src:$CODE/tools:$CODE PYTHONUNBUFFERED=1
NS=$(echo $SEEDS | wc -w); WK=$(( (${SLURM_CPUS_PER_TASK:-24} - 2 * NS) / (2 * NS) )); [ $WK -gt 9 ] && WK=9; [ $WK -lt 2 ] && WK=2
one() {
  local TAG=$1 SET=$2 k=$3 GPU=$4; local RUN=$E/runsF/$TAG/seed$k T0=$(date +%s)
  export CUDA_VISIBLE_DEVICES=$GPU
  if [ ! -f $RUN/DONE ]; then
    OMP_NUM_THREADS=1 $PY -m tools.t434.iter_pilot_train --config $CODE/tools/minicandi/configs/t434/final_mm_nd_trainonly.json \
      --tables $TB --seed $k --out $RUN --remap /scratch/mforooz=$R --set "$SET" --device cuda --workers $WK || return 1
  fi
  $PY -c "
import os, torch
p = '$RUN/ckpt.pt'; ck = torch.load(p, map_location='cpu', weights_only=False)
c = {k: (v.replace('$L/root', '$SRC') if isinstance(v, str) else v) for k, v in ck['config'].items()}
if c != ck['config']:
  ck['config'] = c; torch.save(ck, p + '.tmp'); os.replace(p + '.tmp', p)
" || return 1
  local T1=$(date +%s); echo "=== $TAG seed $k trained $(date) train_seconds_this_job $((T1 - T0))"
  local EK=$E/ekF/${TAG}_s$k.json
  if [ ! -f $EK.done ]; then
    OMP_NUM_THREADS=2 SLURM_CPUS_PER_TASK=$((WK + 1)) bash $KIT/score.sh $RUN $EK --name ${TAG}_s$k --code $CODE \
      --workers $((WK > 7 ? 7 : WK)) --crps-workers 2 || return 1
    touch $EK.done; echo "=== $TAG seed $k kit scored $(date) kit_seconds $(($(date +%s) - T1))"
  fi
  echo "=== $TAG seed $k done $(date) total_seconds $(($(date +%s) - T0))"
}
mkdir -p $E/logs $E/ekF $E/runsF
pids=()
for k in $SEEDS; do
  one $TAGA "$SETA" $k 0 >> $E/logs/F_${TAGA}_s$k.log 2>&1 & pids+=($!)
  one $TAGB "$SETB" $k 1 >> $E/logs/F_${TAGB}_s$k.log 2>&1 & pids+=($!)
done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
for t in $TAGA $TAGB; do for k in $SEEDS; do grep -h "^===\|Error\|error" $E/logs/F_${t}_s$k.log | tail -4; done; done
echo "=== job done $(date) rc $rc"; exit $rc
