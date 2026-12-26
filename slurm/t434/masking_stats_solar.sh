#!/bin/bash
# t434 masking: sampler statistics (no GPU, no counts read).  sbatch masking_stats_solar.sh <name> '<--set JSON>'
#SBATCH -A compbio-lab
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=0-00:30
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
E=/project/compbio-lab/mfa76/explore/masking
cd $E/code
export PYTHONPATH=$E/code/src:$E/code/tools:$E/code PYTHONUNBUFFERED=1 OMP_NUM_THREADS=1
/project/compbio-lab/mfa76/envs/t412/bin/python -m tools.t434.mask_stats --config $D/runs/c1_base/seed0/pilot_config.json \
  --tables $D/pt_tr/tables/eic --evalset $D/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json \
  --out $E/out/stats_${1:?name}.json --plans 20000 --set "${2:-{\}}"
