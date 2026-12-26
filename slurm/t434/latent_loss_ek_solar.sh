#!/bin/bash
# t434 latent_loss: score finished pilot runs with the shared ruler (explore/evalkit), 2 at a time.
#   sbatch -J ll_ek -o $E/logs/%x-%j.out latent_loss_ek_solar.sh "<arm>:<seed> <arm>:<seed> ..."
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=0-03:00
#SBATCH --requeue
set -uo pipefail
E=/project/compbio-lab/mfa76/explore/latent_loss; KIT=/project/compbio-lab/mfa76/explore/evalkit
mkdir -p $E/ek
one() { local a=${1%%:*} k=${1##*:}; local EK=$E/ek/${a}_s$k.json
  [ -f $EK.done ] && return 0; [ -f $E/runs/$a/seed$k/DONE ] || { echo "no DONE: $1"; return 1; }
  SLURM_CPUS_PER_TASK=6 bash $KIT/score.sh $E/runs/$a/seed$k $EK --name ${a}_s$k --code $E/code > $E/logs/ek_${a}_s$k.log 2>&1 && touch $EK.done; }
rc=0; set -- $1
while [ $# -gt 0 ]; do one $1 & p1=$!; p2=""; [ $# -gt 1 ] && { one $2 & p2=$!; }
  wait $p1 || rc=1; [ -z "$p2" ] || wait $p2 || rc=1; shift; [ $# -gt 0 ] && shift; done
echo "=== done $(date) rc $rc"; exit $rc
