#!/bin/bash
#SBATCH -J t412merge
#SBATCH -A compbio-lab
#SBATCH -w cs-venus-03
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH --output=/project/compbio-lab/mfa76/slurm-logs/%x-%j.out
set -euo pipefail
# CODE: the code dir to run (default the original fast-loop copy)
cd "${CODE:-/project/compbio-lab/mfa76/t412/code}"; export PYTHONPATH=$PWD/src:$PWD/tools
D=/project/compbio-lab/mfa76/t412/data; S=/project/compbio-lab/mfa76/t412/synth
for spec in "$@"; do  # spec = set:mix[:syn_frac]
  IFS=: read -r set_ mix frac <<< "$spec"; arm=${set_}__${mix}${frac:+_f$frac}
  FR=(); [ -n "$frac" ] && FR=(--syn-frac "$frac")
  [ -e $D/arms/$arm/tables ] && { echo "skip $arm"; continue; }
  mkdir -p $D/arms/$arm
  /project/compbio-lab/mfa76/envs/t412/bin/python tools/t412/synthgen.py merge --real-tables $D/tables/eic_v1_3_2_c3 \
    --syn-tables $S/$set_/tables/synth --mix $mix --genome $D/genome \
    --exclude-experiments tools/t412/pefold_exclude.txt "${FR[@]}" --out $D/arms/$arm/tables --name eic_v1_3_2_c3_$mix
  echo "built $arm"
done
echo done
