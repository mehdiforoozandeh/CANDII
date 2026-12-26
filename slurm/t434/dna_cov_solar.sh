#!/bin/bash
# t434 dna-encoder part 3: the pilot scorer (coverage, predicted mean over count) on full-recipe
# runs, on the 200 chr21 regions. Reads validation targets from the project file system.
#   sbatch -p cs-gpu-research -J dn_cov -o $E/logs/%x-%j.out dna_cov_solar.sh "<tag> <tag> ..." "<seeds>"
# env CODE: the code tree of the runs (default explore/dna/code). Rerun-safe (covF/<tag>_s<k>.json.done).
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:l40s:1
#SBATCH --cpus-per-task=36
#SBATCH --mem=96G
#SBATCH --time=0-04:00
#SBATCH --requeue
set -uo pipefail
E=/project/compbio-lab/mfa76/explore/dna
D=/project/compbio-lab/mfa76/t434_iter            # read only
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
TB=$D/pt_full/tables/eic
EV=$D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json
CODE=${CODE:-$E/code}; cd $CODE
export PYTHONPATH=$CODE/src:$CODE/tools:$E/code:$CODE PYTHONUNBUFFERED=1 OMP_NUM_THREADS=5
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-x} tags $1 seeds $2 code $CODE"; mkdir -p $E/covF
one() {
  local OUT=$E/covF/$1_s$2.json
  [ -f $OUT.done ] && return 0
  # the scorer of explore/dna/code (it writes mu_sum and y_sum); the model code comes from $CODE
  $PY $E/code/tools/t434/iter_pilot.py --runs $E/runsF/$1/seed$2 --tables $TB --evalset $EV --out $OUT \
     --specs "k=1" --windows 200 --region-bins 2048 --coarse 40,200 --chroms chr21 > $E/logs/cov_$1_s$2.log 2>&1 && touch $OUT.done
}
rc=0
for t in $1; do
  pids=(); for k in $2; do one $t $k & pids+=($!); done
  for p in "${pids[@]}"; do wait $p || rc=1; done
  echo "=== $t done $(date)"
done
echo "=== job done $(date) rc $rc"; exit $rc
