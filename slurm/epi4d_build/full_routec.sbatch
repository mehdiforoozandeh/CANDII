#!/bin/bash
#SBATCH --job-name=epi4d_full_routec
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000M
#SBATCH --time=6:00:00
# Route C batch after the time box (ruling 44, cutoff 2026-12-22 08:00 UTC): submitted with --begin=08:30 UTC and
# afterany on the time-box job, so the d table already holds every measured d. Lists every track of this cluster with
# no final d, gives it route C d (route_c.py; a control takes route C of its ChIP experiment), submits one array, exits.
# Env: CL (fir|nibi), CODE, THROTTLE.
set -uo pipefail
[ "$CL" = nibi ] && bash $CODE/tools/epi4d_build/want_fill.sh 6000
PREP_ARGS=--route-c bash $CODE/tools/epi4d_build/full_submit.sh $CL $CODE ${CL:0:1}routeC ${THROTTLE:-250} 0
