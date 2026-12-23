#!/bin/bash
# sbatch with patience, for Cromwell leaders that run unattended (DRAC holiday block 2026-12-23..2027-01-05).
# Nibi refuses a submit past 1,000 queued jobs per user; the queue is shared with other routes, so a refusal is
# waited out (60 s steps, up to 12 h) and not turned into a failed task. Any other error passes through at once.
# Installed as <dir>/sbatch, first on PATH of the leader.
REAL=/opt/software/slurm/bin/sbatch
for i in $(seq 1 720); do
  out=$($REAL "$@" 2>&1); rc=$?
  [ $rc = 0 ] && { echo "$out"; exit 0; }
  case "$out" in
    *MaxSubmit*|*[Ll]imit*|*"timed out"*|*"try again"*|*"Unable to contact"*|*"not responding"*) sleep 60;;
    *) echo "$out" >&2; exit $rc;;
  esac
done
echo "$out" >&2; exit 1
