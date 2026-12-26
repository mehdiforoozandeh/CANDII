#!/bin/bash
# t434 dna-encoder investigation: a multi-chromosome slice of the dataset copy on Solar (CPU job).
#   sbatch -J dn_slice -o $E/logs/%x-%j.out dna_slice_solar.sh <name> <chroms>
# Same measurement set as the pilot slice (t434_iter/root_tr). Nothing outside $E is written.
#SBATCH -A compbio-lab
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=0-03:00
set -euo pipefail
E=/project/compbio-lab/mfa76/explore/dna
D=/project/compbio-lab/mfa76/t434_iter
NAME=${1:?name}; CHROMS=${2:?chroms}
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
cd $E/code; export PYTHONPATH=$E/code/src:$E/code/tools:$E/code
echo "=== $(hostname) $(date) slice $NAME $CHROMS"
$PY -m tools.t434.ll_slice --src $D/root_full/scratch/mforooz --like $D/root_tr/scratch/mforooz \
    --dst $E/$NAME/scratch/mforooz --chroms $CHROMS
du -sh $E/$NAME; echo "=== done $(date)"
