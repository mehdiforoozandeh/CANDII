#!/bin/bash
# t434 FINAL: the rivals of the imputation, correction and calibration board on tables
# eic_v1_7_acc34of34 (board icc.p256.v1_7). Plan and costs: ../RIVALS_REBUILD.md.
#
#   bash runall.sh            one pass: each rival does its next step and stops (PENDING = a job
#                             runs); repeat until every rival prints its `check:` line
#   bash runall.sh --status   one line per recorded job
#
# It runs the drivers of ../../rivals/<rival>/runall.sh unchanged, with the T434_RIVAL_* variables
# below: scratch kit (never pushed; Fir /project is at its file limit), the new evaluation set,
# the identity run final_mm_nd_trainonly/seed0 (its checkpoint is never read), outputs under
# /scratch/mforooz/t434/final/rivals, ledgers and pulled files in this folder, job names
# t434_frival_*. Settings are those of the eic_v1_3 runs: ChromImpute on CPU; Avocado (60 epochs)
# and eDICE (50 epochs) on one Fir GPU slice, on the position panels that the CPU probes build
# (T434_RIVAL_PANEL_ONLY stops the two CPU drivers after the panel). The Average's two jobs were
# submitted by slurm/t434/rival_score.sh (average/JOBS.tsv). Every sbatch passes the budget gate.
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OLD=$HERE/../../rivals
export T434_RIVAL_KITDIR=/scratch/mforooz/t434/final/kit_T434F2
export T434_RIVAL_EV=/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json
export T434_RIVAL_EVSHA=f2b197f2008284b0c2777db17a1bbe3e360f4dc147ff8c2f5e1a2cf97d2db282
export T434_RIVAL_BASE=/scratch/mforooz/t434/final/icc/baselines
export T434_RIVAL_RUN=/scratch/mforooz/t434/final/runs/final_mm_nd_trainonly/seed0
export T434_RIVAL_ROOT=/scratch/mforooz/t434/final/rivals
export T434_RIVAL_LEDGERS=cruxvault/results/t434/final/rivals
export T434_RIVAL_PREFIX=t434_frival_
export T434_RIVAL_STORE_TIME=6:00:00 T434_RIVAL_STORE_CAP=48
export T434_RIVAL_PANEL_ONLY=1
export T434_C13_CAP=${T434_C13_CAP:-100}   # ChromImpute: 80 on eic_v1_3 (66.9 measured); the new tables hold 15 % more training tracks
rc=0
for r in chromimpute avocado edice; do
  echo "== final/rivals/$r"
  bash "$OLD/$r/runall.sh" ${@+"$@"} || rc=1
done
echo "== final/rivals/gpu"
if [ "${1:-}" = --status ] || ssh -o BatchMode=yes fir "test -f $T434_RIVAL_ROOT/avocado/panel/panel.json && test -f $T434_RIVAL_ROOT/edice/work/panel.json" </dev/null 2>/dev/null; then
  bash "$OLD/gpu/runall.sh" ${@+"$@"} || rc=1
else
  echo "PENDING the two position panels (the CPU probes of avocado and edice)"
fi
exit $rc
