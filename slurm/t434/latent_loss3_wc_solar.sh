#!/bin/bash
# t434 latent_loss round 3: evalkit score on whole chr21 (--whole-chrom) of the 3 seeds of one arm,
# in parallel on one GPU. Rerun-safe (the kit continues after the last finished target).
#   sbatch -p cs-gpu-research -J ll3wc_<tag> -o $E/logs/%x-%j.out latent_loss3_wc_solar.sh <tag> <code dir>
#SBATCH -A compbio-lab
#SBATCH --gres=gpu:l40s:1
#SBATCH --cpus-per-task=24
#SBATCH --mem=96G
#SBATCH --time=0-02:00
#SBATCH --requeue
set -uo pipefail
E=/project/compbio-lab/mfa76/explore/latent_loss; KIT=/project/compbio-lab/mfa76/explore/evalkit
TAG=${1:?tag}; CODE=${2:-$E/code}; mkdir -p $E/ek3wc
echo "=== $(hostname) $(date) job ${SLURM_JOB_ID:-local} whole chr21 $TAG"
pids=()
for k in 0 1 2; do
  ( EK=$E/ek3wc/${TAG}_s$k.json; [ -f $EK.done ] && exit 0
    SLURM_CPUS_PER_TASK=8 bash $KIT/score.sh $E/runs3/$TAG/seed$k $EK --name ${TAG}_s$k --code $CODE --whole-chrom && touch $EK.done
  ) > $E/logs/r3wc_${TAG}_s$k.log 2>&1 & pids+=($!)
done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
tail -n 2 $E/logs/r3wc_${TAG}_s?.log; echo "=== job done $(date) rc $rc"; exit $rc
