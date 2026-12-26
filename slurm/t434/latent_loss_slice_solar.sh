#!/bin/bash
# t434 latent_loss round 2: build two slices of the complete dataset copy (same measurement set as
# the pilot slice): root_c8 (counts of chr8 and chr21) and root_h (counts of chr1 and chr21, and
# the pseudo-replicate halves of chr1). CPU only; rerun-safe (existing files are skipped).
#SBATCH -A compbio-lab
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH --time=0-02:00
set -euo pipefail
E=/project/compbio-lab/mfa76/explore/latent_loss; D=/project/compbio-lab/mfa76/t434_iter
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
cd $E/code; export PYTHONPATH=$E/code
$PY -m tools.t434.ll_slice --src $D/root_full/scratch/mforooz --like $D/root_tr/scratch/mforooz --dst $E/root_c8/scratch/mforooz --chroms chr8,chr21
$PY -m tools.t434.ll_slice --src $D/root_full/scratch/mforooz --like $D/root_tr/scratch/mforooz --dst $E/root_h/scratch/mforooz --chroms chr1,chr21 --pr-chroms chr1
du -sh $E/root_c8 $E/root_h; find $E/root_h -name "pr1.h5" | wc -l; echo "=== done $(date)"
