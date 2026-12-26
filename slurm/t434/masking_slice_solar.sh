#!/bin/bash
# t434 masking round 2: build the pilot copy with chr1, chr8, chr21 and the halves (CPU only).
#SBATCH -A compbio-lab
#SBATCH --cpus-per-task=6
#SBATCH --mem=16G
#SBATCH --time=0-02:00
set -euo pipefail
D=/project/compbio-lab/mfa76/t434_iter
E=/project/compbio-lab/mfa76/explore/masking
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
$PY $E/code/tools/t434/masking_slice.py $D/root_tr /project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34/root $E/root_h --threads 6
mkdir -p $E/pt_h/tables/eic
for f in $D/pt_tr/tables/eic/*; do sed "s#$D/root_tr#$E/root_h#g" $f > $E/pt_h/tables/eic/$(basename $f); done
[ -e $E/pt_h/genome ] || ln -s $D/pt/genome $E/pt_h/genome
du -sh $E/root_h; echo SLICE_DONE
