#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=7-00:00:00
# Runs one script every $EVERY seconds inside one long job, so a loop needs no new job slot during the
# DRAC holiday block (Fir's per-user queue was full of other jobs on 2026-12-23). Queue two of these,
# the second with --dependency=afterany on the first, to cover 14 days.
#   EVERY=3600 SCRIPT=<path> [CLUSTER=..] sbatch --export=ALL -J <name> -o <log> loop_job.sh
set -u
export LOOP=1
END=${END:-2027-01-06}
while [ "$(date -u +%F)" \< "$END" ]; do
  [ -e $HOME/epi4d_guard_STOP ] && break
  timeout 7000 bash ${SCRIPT:?} || echo "$(date -u +%FT%TZ) run exited rc $?"
  sleep ${EVERY:?}
done
