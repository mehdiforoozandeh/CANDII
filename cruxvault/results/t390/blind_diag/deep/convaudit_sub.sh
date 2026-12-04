#!/bin/bash
# convaudit_sub.sh: the conversion-audit jobs on Nibi (variants x5, rescore x2, QN mask x2)
D=/scratch/mforooz/eicx_blind/diag2/conversion_audit; C=/scratch/mforooz/eicx_blind/entry/code
ENV='source /etc/profile >/dev/null 2>&1; module load StdEnv/2023 python/3.11 scipy-stack; export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2; virtualenv -q --no-download --system-site-packages $SLURM_TMPDIR/venv; source $SLURM_TMPDIR/venv/bin/activate; pip install -q --no-index h5py pyBigWig'
SB="sbatch --parsable --account=def-maxwl --gres=none --cpus-per-task=2 --time=1:00:00 --output=$D/logs/%x_%j.out"
mkdir -p $D/logs $D/variants $D/rescore $D/qnmask
# variants use diag/code (same conversion md5s as entry/code; entry/code lacks tools/eic_decomp)
# lambda_bg of the 2019 truth (Max s23 output/blind_depth/depth_compare.tsv, column lambda_bg)
for TL in C05M17:4.62237 C38M22:4.95558 C19M22:4.55512 C40M16:4.95558 C12M02:2.70397; do
  T=${TL%%:*}; L=${TL##*:}
  J=$($SB --mem=32G --job-name=ca_var_$T --wrap="$ENV; set -euo pipefail; cd $D; python $D/convaudit_variants.py --code /scratch/mforooz/eicx_blind/diag/code --track $T --lam-truth $L --out $D/variants")
  echo "variants $T $J" | tee -a $D/JOBS.txt
done
if [ "${1:-}" = "variants-only" ]; then exit 0; fi   # (the 2nd submission, 29283664-68, ran variants only; duplicates 29283669-72 cancelled)
BL=$C/src/candi/bench/assets/hg38.blacklist.bed.gz
for T in C05M17 C19M22; do
  J=$($SB --mem=48G --job-name=ca_rescore_$T --wrap="$ENV; set -euo pipefail; cd $D; python $D/convaudit_rescore.py $T /scratch/mforooz/eicx_blind/score_raw/raw/$T/$T.npy /scratch/maxwl/epi_imputation/data/synapse/blind_truth/$T.bigwig /scratch/mforooz/eicx_blind/score_raw/scores/moesm2_$T.tsv $BL $D/rescore/$T.json")
  echo "rescore $T $J" | tee -a $D/JOBS.txt
  J=$($SB --mem=64G --job-name=ca_qnmask_$T --wrap="$ENV; set -euo pipefail; cd $D; python $D/convaudit_qnmask.py $C $T $D/qnmask")
  echo "qnmask $T $J" | tee -a $D/JOBS.txt
done
