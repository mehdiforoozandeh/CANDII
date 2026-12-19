# slurm/t434

Submitters for task t434 (final miniCANDI EIC recipe). Rules for every script here:

1. Push a kit `T434C<n>` first (`tools/onion_kit/push_kit.sh`). Run one probe at real scale before a
   batch. If the probe projects a cost above the chunk's cap (`tools/t434/budget_caps.tsv`), submit
   nothing more and report the measured rate.
2. Before every `sbatch`, call `python -m tools.t434.budget gate --add <cpu_h>`. It exits nonzero
   (the budget STOP) when the measured use plus pending caps plus the request reaches 6,000 CPU-h.
3. Before every blind job, call `python -m tools.t434.prereg gate --look <id>`. It exits 0 only
   when the look's registration commit is on `origin/exp/t434-final-recipe`.
4. Job names start with `t434_`. Use `--account=def-maxwl --gres=none --export=ALL`, at most
   4000 MB per core, and an array throttle of `%12` for torch jobs. Chain only on live jobs.
5. Record every job as a row of `cruxvault/results/t434/<folder>/JOBS.tsv`, columns
   `name, cluster, job_id, array, cpus, time_limit, cpu_h_cap, submitted_utc` (UTC, ISO 8601 with
   `Z`). `budget used` reads `sacct` for these ids; `prereg check` compares `submitted_utc` with
   the registration commit.
6. Cluster order: Fir; Nibi if the probe is pending after 2 h; then Solar.
