#!/bin/bash
# Second round of FASTQ count workers for the DRAC holiday block: starts after every first-round worker
# ended (afterany), so every lock in meta/locks is stale; task 0 clears them, the others wait 2 min.
# Counted units are skipped by the worker; failed ones are not retried.
if [ "$SLURM_ARRAY_TASK_ID" = 0 ]; then rm -rf /scratch/mforooz/epi4d_build/fastq/meta/locks/*.lock; else sleep 120; fi
exec bash /scratch/mforooz/epi4d_build/fastq/code/fastq_count_worker.sbatch
