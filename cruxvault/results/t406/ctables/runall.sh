#!/bin/bash
# t406 CT: control-filtered tables eic_v1_3_2 (tools/t406/filter_controls.py; CTABLES.md).
#
#   bash runall.sh
#
# No arguments. Fir only (login node; the Average takes a few minutes). Skip-if-exists: each product
# is built only when absent; a present product must match the sha256 below (the tables also pass
# `filter_controls verify`, a byte-exact rebuild from eic_v1_3_1). Steps:
#   0. code     frozen code copy $C/code (tools/ and src/ of this repo), copied once when absent
#   1. tables   /project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2 from eic_v1_3_1
#   2. average  /scratch/mforooz/onion/aux/eic_v1_3_2_average.h5 from eic_v1_3_1_average.h5
#   3. dense    /project/def-maxwl/mforooz/ONION/eval/eic_v1_3_2/evalset.json (eval/eic_v1_3 args)
#   4. sparse   /scratch/mforooz/t406/sparse_v132/evalset_sparse.json (sparse_set build, committed
#               blind profile; its assignment must equal ../sparse/assignment.tsv)
# Last line: `BUILT eic_v1_3_2 <rows of measurements.tsv>` (2683). ssh exit 69 or 255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
H=fir
SSH=(ssh -o BatchMode=yes "$H")
C=/scratch/mforooz/t406/CT
O=/project/def-maxwl/mforooz/ONION
BASE=$O/tables/eic_v1_3_1
NEW=$O/tables/eic_v1_3_2
REF_AVG=/scratch/mforooz/onion/aux/eic_v1_3_1_average.h5
AVG=/scratch/mforooz/onion/aux/eic_v1_3_2_average.h5
EV=$O/eval/eic_v1_3_2/evalset.json
SP=/scratch/mforooz/t406/sparse_v132
PY=/project/6014832/mforooz/EpiDenoise/candi_venv/bin/python
STRATA=/project/6014832/mforooz/ONION/eval/strata/masks.h5

if ! "${SSH[@]}" "test -d $C/code/tools" 2>/dev/null; then
  "${SSH[@]}" "mkdir -p $C/code" 2>/dev/null
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools" "$REPO/src" "$H:$C/code/"
fi
rsync -a -e 'ssh -o BatchMode=yes' "$REPO/cruxvault/results/t406/tracks.tsv" \
  "$REPO/cruxvault/results/t406/sparse/blind_profile.tsv" "$H:$C/"

"${SSH[@]}" bash -s 2>/dev/null <<EOF
set -euo pipefail
cd $C/code
export PYTHONPATH=\$PWD/src:\$PWD/tools:\$PWD
if [ -d $NEW ]; then
  python3 -m tools.t406.filter_controls verify --base $BASE --out $NEW > $C/tables.log
else
  python3 -m tools.t406.filter_controls build --base $BASE --out $NEW \
    --dropped-tsv $C/dropped_controls.tsv > $C/tables.log
fi
[ -f $AVG ] || nice $PY -m tools.t406.filter_controls average --reference $REF_AVG --tables $NEW \
  --out $AVG > $C/average.log
[ -f $EV ] || $PY -m tools.onion_eval.evalset build --tables $NEW --strata $STRATA \
  --n-regions 256 --n-fit-regions 16 --seed 0 --out $EV > $C/evalset.log
if [ ! -f $SP/evalset_sparse.json ]; then
  mkdir -p $SP/build
  python3 -m tools.t406.sparse_set build --evalset $EV --tables $NEW --index $C/tracks.tsv \
    --blind-profile $C/blind_profile.tsv --out $SP/build --evalset-out $SP/evalset_sparse.json
  cmp $SP/build/assignment.tsv /scratch/mforooz/t406/sparse/assignment.tsv
fi
sha256sum -c --quiet <<'SUMS'
83665c10ad75b26bd9069bbfc05f79b2fc492a12aad0d1daca7028220ca1e36b  $NEW/build_info.json
10822e3afbfa6f3e3246f83d920738d37822491f431556c4769350cf9f360f1c  $NEW/measurements.tsv
0062de8c49f0d7af2a42110aeed342c465a257d1f82a8476ce6102450456e5f0  $AVG
e39b6c43783d50d2354882271e9c5cb5e411f9b73cedaf064d9d9a218162b2bb  $EV
8bd23a9ae8bf6dcd033e34909e8cc8790934c5b009155dad6ad9107152807158  $SP/evalset_sparse.json
SUMS
tail -1 $C/tables.log
EOF
