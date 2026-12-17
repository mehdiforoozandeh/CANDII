#!/bin/bash
#SBATCH -A compbio-lab
#SBATCH -J epi4d_cost
#SBATCH -c 1
#SBATCH --mem=24G
#SBATCH -t 4:00:00
#SBATCH -o /project/compbio-lab/mfa76/epi4d_conversion/logs/cost_%j.out
# Cost of the recipe CLI alone, genome-wide (chr1-22, X), one bigWig per development pair, one core.
# env VARIANT_CHIP, VARIANT_CUT. Writes out/cost/<srx>.npz (+ .json) and prints /usr/bin/time -v lines.
set -uo pipefail
W=/project/compbio-lab/mfa76/epi4d_conversion; PY=/project/compbio-lab/mfa76/envs/epi4d_conv/bin/python
mkdir -p $W/out/cost; echo "start $(date) $(hostname)"
tail -n +2 $W/work/enc_fraglen_dev.tsv >/dev/null
$PY - <<'P' > $W/work/cost_args.tsv
import pandas as pd
p = pd.read_csv("/project/compbio-lab/mfa76/epi4d_conversion/work/dev_pairs.tsv", sep="\t")
t = pd.read_csv("/project/compbio-lab/mfa76/epi4d_conversion/work/enc_fraglen_by_target.tsv", sep="\t", index_col=0)
for r in p.itertuples():
    mode = {"ATAC-seq": "atac", "DNase-seq": "dnase"}.get(r.assay, "chip")
    d = int(round(t.loc[r.assay, "50%"])) if mode == "chip" else 150
    print(r.srx, mode, int(r.read_length), d, sep="\t")
P
while IFS=$'\t' read -r srx mode L d; do
  v=${VARIANT_CHIP:-localp1}; [ $mode != chip ] && v=${VARIANT_CUT:-random}
  echo "== $srx $mode L=$L d=$d variant=$v"
  /usr/bin/time -v $PY $W/code/recipe.py $W/data/bw/$srx.bw $W/out/cost/$srx.npz --mode $mode --L $L --d $d --variant $v 2>&1 \
    | grep -E "^\{|Elapsed|Maximum resident|User time|System time"
done < $W/work/cost_args.tsv
echo "end $(date)"
