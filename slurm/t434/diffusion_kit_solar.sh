#!/bin/bash
# t434 diffusion: score one run with the shared kit (explore/evalkit), once per sampler spec.
#   sbatch -p cs-gpu-research --requeue --gres=gpu:rtx_a5000:1 -J t434_df_K_<tag>_s<k> -o $E/logs/%x-%j.out \
#       diffusion_kit_solar.sh <tag> <seed> "<name>=<spec>;<name>=<spec>"      (spec "" = one plain pass)
# Sampler specs are scored under full inputs only and without crps (env SAMPLER_ARGS overrides).
# Writes $E/kit/<tag>_s<seed>_<name>.json. Rerun-safe: the kit continues after the last finished target.
#SBATCH -A compbio-lab
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --time=0-03:00
set -euo pipefail
KIT=/project/compbio-lab/mfa76/explore/evalkit
E=/project/compbio-lab/mfa76/explore/diffusion
TAG=${1:?tag}; SEED=${2:?seed}; LIST=${3:?specs}
mkdir -p $E/kit
IFS=';' read -ra ITEMS <<< "$LIST"
for it in "${ITEMS[@]}"; do
  name=${it%%=*}; spec=${it#*=}
  out=$E/kit/${TAG}_s${SEED}_$name.json
  if [ -z "$spec" ]; then
    bash $KIT/score.sh $E/runs/$TAG/seed$SEED $out --name ${TAG}_${name}_s$SEED --code $E/code
  else
    DF_SPEC="$spec" bash $KIT/score.sh $E/runs/$TAG/seed$SEED $out --name ${TAG}_${name}_s$SEED --code $E/code \
      --adapter t434.diffusion_adapter:sampler ${SAMPLER_ARGS:---conds full --no-crps}
  fi
done
