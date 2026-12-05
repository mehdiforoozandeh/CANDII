## Common rules for every Epi4D builder (t405)
- Plan file: /Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t405-build/.orchestrate/plan.md . Read its "## Goal", "## Acceptance criteria" and your own chunk section first (find it with grep -n '^### <id> '). Contract: cruxvault/INSTRUCTIONS/BigDataSet-Dec01/{DECISIONS,PLAN,DESIGN,SPEC}.md in your worktree. Pilot code: cruxvault/results/t399/pilot/. Do not edit the plan file.
- Ground truth to verify first: `git -C <worktree> log --oneline -1` contains ec142472 (PI rows 21-23 and A42 in DECISIONS.md); the files and signatures your chunk builds on exist.
- Do not create or edit any file outside your owned set. If the task needs one, stop and say so on the slip.
- Python: /Users/mforooz/miniforge3/envs/candii/bin/python, and `export PYTHONPATH=$PWD/src` (worktree root) before pytest, or pytest tests the main checkout. Run your Test command with the worktree as working directory, before you return.
- Clusters: reach them only with `hpc run nibi '<cmd>'` / `hpc run solar '<cmd>'`; raw ssh/rsync need `-o BatchMode=yes` (rsync: `-e 'ssh -o BatchMode=yes'`, quote remote globs). Fir is reachable again (2026-12-04): `hpc run fir` for reads; do not submit on Fir without a plan line that says so; never touch Fir jobs 8232248-8232250, 8481338-8481345, 8493749-8493755. If hpc exits 69, stop and report. Never authenticate.
- Nothing runs on a login node or the Solar head node cs-star2 beyond sbatch/squeue/sacct/srun launches. Solar jobs: `-A compbio-lab -w cs-venus-03`, data only in /localscratch/mfa76. Nibi: always set --time (default 15 min); omit --partition; work dir /scratch/mforooz/epi4d. Never delete on Nibi /scratch; report "Disk quota exceeded".
- No dataset moves through this laptop. Metadata under ~100 MB is fine.
- Never poll a scheduler in a loop: one check per step. Submit cluster jobs, record their ids on the slip and in your owned jobs.tsv, and return; the foreman owns waiting. Give every long job a cheap progress marker in its first 30 minutes. sbatch: a comma inside --export=ALL,VAR=a,b is split; export in the shell and pass --export=ALL. Job names start with `e4b_`.
- Never resubmit Solar pilot jobs 489403-489503, 489995-490021, 490584, 492380, or touch Solar job 497150 or Fir jobs 8232248-8232250, 8481338-8481345.
- No new dependency or environment change on the laptop. Cluster envs are set up only by C4.
- Report what failed and why, and what you did not check. Keep tool output small. Write md files in plain technical English, no em-dashes.
- Commit step: `git -C <worktree> add <owned files> && git -C <worktree> commit -m "t405 <id> <name>"`. Do not push.
- Return the slip below and nothing else. No ELI5, no TL;DR, no "What I need from you" block. The Open line is the only place for an ask.

## <id>: done | partial | blocked
Branch: <name>   Base: <sha and subject>
Commit: <sha>
Files changed: <paths>
Tests: <command> -> <pass/fail, counts, failing lines if any>
Serves: <plan Serves line>
Cost: <measured CPU-h / job-h with the command, or none>
Jobs: <id, cluster, purpose, state, or none>
Deviations from the brief: <none, or what and why>
Failed: <none, or what and why>
Not checked: <none, or what>
Open: <none, or what a human must decide>
