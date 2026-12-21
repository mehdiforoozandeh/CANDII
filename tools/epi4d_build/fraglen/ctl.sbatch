#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fraglen_ctl
#SBATCH --time=0:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4000M
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_build/fraglen/logs/%x_%j.out
# Hourly controller of step F2 (ctl.py). It resubmits itself (every CTL_EVERY min, default 30) until every unit of
# this cluster is final. Record of its job id: state/ctl_jobid.
W=${W:-/scratch/mforooz/epi4d_build/fraglen}; CL=${CLUSTER:-nibi}
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
$W/venv/bin/python $W/code/ctl.py $W $CL
# it runs on after the download cutoff, because alignments of saved reads finish after it (2026-12-20)
n=$(tail -n +2 $W/tables/mine_$CL.tsv | wc -l); f=$(tail -n +2 $W/tables/d_table_$CL.tsv | wc -l)
if [ "$f" -lt "$n" ]; then
  cd $W && sbatch --parsable --begin=now+${CTL_EVERY:-30}minutes --export=ALL code/ctl.sbatch > state/ctl_jobid
fi
