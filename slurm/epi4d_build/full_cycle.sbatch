#!/bin/bash
#SBATCH --job-name=epi4d_full_cycle
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000M
#SBATCH --time=0:20:00
# Picks up tracks whose fragment length became final since the last batch (BUILD_PLAN F3): every 2 h, runs
# full_submit.sh for a new batch named by the UTC hour, then submits itself again. Stops after STOP_UTC (default
# 2026-12-22T10:00:00, 2 h after the cutoff of ruling 44); the route C batch after the cutoff is submitted by hand.
# Env: CL (fir|nibi), CODE, THROTTLE, STOP_UTC. On Nibi it first fills missing source sizes (want_fill.sh).  Submit: CL=fir CODE=... sbatch --account=def-maxwl --gres=none --export=ALL --begin=now+2hours full_cycle.sbatch
set -uo pipefail
STOP=${STOP_UTC:-2026-12-22T10:00:00}
B=${CL:0:1}$(date -u +%m%d_%H%M)
[ "$CL" = nibi ] && bash $CODE/tools/epi4d_build/want_fill.sh 2000
bash $CODE/tools/epi4d_build/full_submit.sh $CL $CODE $B ${THROTTLE:-150} 0
if [ "$(date -u +%s)" -lt "$(date -u -d $STOP +%s)" ]; then
  sbatch --account=def-maxwl --gres=none --export=ALL --begin=now+2hours \
    --output=/scratch/mforooz/epi4d_build/converter/full/logs/cycle_%j.out $CODE/slurm/epi4d_build/full_cycle.sbatch
fi
