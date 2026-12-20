#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fraglen_timebox
#SBATCH --time=0:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000M
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_build/fraglen/logs/%x_%j.out
# Time box of step F2 (ruling 36): submitted with --begin at hour 24 (2026-12-21 11:25 UTC). Cancels this route's
# worker arrays and controller, marks every unfinished experiment d_route C, d_reason "time box".
W=${W:-/scratch/mforooz/epi4d_build/fraglen}; CL=${CLUSTER:-nibi}
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
$W/venv/bin/python $W/code/ctl.py $W $CL --timebox
