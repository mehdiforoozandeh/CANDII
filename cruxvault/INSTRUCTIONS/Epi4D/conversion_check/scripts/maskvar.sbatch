#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_maskvar
#SBATCH --cpus-per-task=30
#SBATCH --mem=120000M
#SBATCH --time=3:00:00
#SBATCH --output=/scratch/mforooz/epi4d_caonly/logs/maskvar_%A_%a.out
# Genome-wide mask variants on one spent pair (DIAGNOSIS.md section 3.1). env: SRX, PAIRS, ENCFL, MASKLIST (space-separated
# mask names under mapq/masks); array i = mask i.
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
W=/scratch/mforooz/epi4d_caonly; PY=$W/venv/bin/python; cd $W
MASKS=(${MASKLIST:-lowmapq_k50 gap12_k100 gap18_k100})
M=${MASKS[$SLURM_ARRAY_TASK_ID]}; T=mv_$M; mkdir -p diag
CHROMS=$(echo chr{1..22} chrX | tr ' ' ,)
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2
[ -s diag/$SRX.$T.metrics.tsv ] || { $PY code/diag_pair.py --pair-tsv $PAIRS --srx $SRX --data data --out diag --enc-fraglen $ENCFL --chroms $CHROMS --tag $T --mask mapq/masks/$M.bed.gz --only-mask
  $PY code/metrics.py diag/$SRX.$T.npz --ref-dir data/ref --out diag/$SRX.$T.metrics.tsv; rm -f diag/$SRX.$T.npz; }
