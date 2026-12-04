---
title: handoff, Epi4D build foreman
kind: handoff
created: 2026-12-04
for: a fresh long-horizon foreman agent
---

# Handoff: Epi4D build foreman (2026-12-04)

## 1. Goal

Run the Epi4D build to its definition of done as a long-horizon foreman: orchestrate subagents, watch every job to its end, record every decision on disk, and surface to the PI only strategic decisions and security or cluster issues.

Epi4D size (CAM terms, i.e. cell types, assay types, measurements): 330 cell types, 15 assays + control, 5,420 measurements.

## 2. Read these first, in order

All paths are under `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/` (call it `REPO`).

1. `REPO/CLAUDE.md`: repo rules (crux tasks, branch per task, what lets a PR merge).
2. `REPO/cruxvault/INSTRUCTIONS/BigDataSet-Dec01/DECISIONS.md`: the PI's 17 decisions of 2026-12-04 and agent decisions A1-A3. This is the contract.
3. `REPO/cruxvault/INSTRUCTIONS/BigDataSet-Dec01/PLAN.md`: budget, steps, 14-day timeline, risks.
4. `REPO/cruxvault/INSTRUCTIONS/BigDataSet-Dec01/DESIGN.md`: data model, growth on each CAM axis, reproducibility and release, view recipes, emulation gates.
5. `REPO/cruxvault/INSTRUCTIONS/BigDataSet-Dec01/SPEC.md`: inclusion rules, counting convention, split rules.
6. `REPO/cruxvault/results/t399/PILOT.md` and `REPO/cruxvault/results/t399/pilot/` (`pilot_run.py`, `submit.sh`, `collect.py`, `verify_gate.py`, `jobids.txt`): the Solar pilot code and its job ledger.
7. `REPO/cruxvault/results/t399/AVAILABILITY.md`: the availability survey behind the catalogue.
8. Skills to load: `longrun` (state on disk across compactions), `orchestrate` (subagents in worktrees), `dispatch` (model per subagent), `slurm-hpc` and `hpc-workspace` (clusters), `crux` (task and finding records), `alacarte` (asking the PI a fork).

## 3. Settled decisions: do not reopen

Every row of `DECISIONS.md` (PI, 2026-12-04). In one line each:
- Scope: cell types with 3+ panel assays; at most 3 measurements per cell type x assay, picked for covariate spread.
- Views: depth ladder, pseudoreplicate halves and control mixing on all; crop36/50 and paired-end-to-single-end emulation on all eligible, each gated against real FASTQ-built EIC rows; nodedup on all accessibility; nodedup and mapq0 on a 10% sample.
- Sources: ENCODE released filtered BAM as base (if our filter matches ENCODE's read counts exactly); EpiATLAS noseq BAM through ENCODE filters; no ChIP-Atlas; all FASTQ work deferred.
- Gates on a stratified sample; Fir, Nibi and Solar in parallel; canary of about 100, then one wave.
- Similarity groups with reweighting; split drawn now from metadata, two test sets (held-out groups; held-out tracks), validation mirrors both.
- Growth on every CAM axis and public, reproducible release are requirements (`DESIGN.md` sections 2 and 3).
- PI rule of 2026-12-03: all Epi4D data preparation takes at most 2 weeks of wall time.

## 4. Verify yourself before trusting

- **The PI's go to build has not been given.** On 2026-12-04 the PI said "don't start building just yet". Ask for the go once (see section 9) before any step of `PLAN.md` section 2 or later. Pilot close-out (section 7) is allowed without the go.
- Budget numbers in `PLAN.md` section 1 are estimates from the pilot (about 8,100 job-h production). Recheck them with `collect.py` output and the canary.
- The cap and scope counts (12,140 before cap, 5,420 after) were computed from `work/units.tsv` in a session scratchpad that will be deleted. Rebuild the unit table with `REPO/cruxvault/results/t399/scripts/build_units.py` (inputs listed in its docstring and in `inputs_manifest.tsv`) and recount before trusting them.
- The pilot's per-step timings were tallied by hand in the last session (164 job-h; gates 64 h; 3 filter passes 77 h). Recompute them with `collect.py`.
- Fir's login node stopped answering at about 2026-12-04 00:30 UTC. Run `hpc status` and one test command before you plan Fir work.

## 5. Never do

- Merge into `main` or push to `main`; approve or sign anything; publish or release Epi4D. The PI does these.
- Authenticate. If `hpc` exits 69 or reports no live connection, tell the PI to run `hpc up <cluster>` (Solar also needs the SFU VPN) and wait.
- Run anything on a login node or the Solar head node beyond `sbatch`, `squeue`, `sacct` and `srun` launches; store no data on a login node. On Solar, every job and every file is on the lab node `cs-venus-03` (account `compbio-lab`, data in `/localscratch/mfa76/`).
- Move any dataset through this laptop.
- Poll a scheduler in a loop (Solar admins kill jobs under RPC load). Check once per step.
- Delete anything on Nibi `/scratch` to make room; report "Disk quota exceeded" to the PI.
- Start compute beyond `PLAN.md` without the PI.
- Resubmit any of these jobs (all finished): every Solar pilot job, i.e. ids 489403-489503, 489995-490021, 490584 and 492380 (ledger: `REPO/cruxvault/results/t399/pilot/jobids.txt`).
- Touch the t401 retrain scoring jobs on Fir (8232248-8232250, 8481338-8481345). They belong to session "miniCANDI EIC board diagnosis" (`local_cbd87810-0886-4a2d-a6c4-087f0d423d7b`), which now watches them.
- Commit the unrelated uncommitted files in `REPO` (`cruxvault/.crux.yaml`, `cruxvault/INSTRUCTIONS/peeling_the_onion/long-horizon prompt.md`, the `Untitled*` files, `.obsidian/`, other `INSTRUCTIONS/` folders). They are not yours.

## 6. Traps

- **Cost estimates.** The first full-build estimate counted gate-only steps as production and was 3x too high. Separate gate cost from production cost in every estimate.
- **MACS2 gate memory.** The gate's `macs2 callpeak` ran out of memory at 16 GB after 17 h on ENCSR000AMI; it passed at 64 GB. Give deep experiments 64 GB and 36 h for the gate step.
- **Task id collision.** Crux task `t403` here means "rewrite the Epi4D build plan" (done), but branch `data-acquisition/t403-encsr806xiu-fix` (PR 79) uses `t403` for another task. Create the build task with `crux task add` and use the id it returns.
- **Shell.** The Bash tool's shell is zsh: an unquoted `$VAR` does not word-split; use arrays. There is no `timeout` on macOS.
- **rsync.** `-o` means `--owner`; pass ssh options as `-e 'ssh -o BatchMode=yes'`, and quote remote globs.
- **sbatch.** A comma inside `--export=ALL,VAR=a,b` is split; export in the shell and pass `--export=ALL`. On Fir, `afterok` on a job finished more than 30 s ago is refused.
- **Fir.** Exclude nodes `fc10713` and `fc10715`. More than 12 parallel torch imports from the shared venv fail.
- **crux CLI.** Run it from inside `REPO/cruxvault` as `/Users/mforooz/miniforge3/envs/candii/bin/python ~/.claude/skills/crux/scaffold/crux.py <verb>`.
- **Concurrent sessions.** Other sessions work in this repo. Scope every `git add` to your files, and work in your own worktree.

## 7. State (checked 2026-12-04)

- **Spec branch:** `data-acquisition/t399-epi4d-spec` (draft PR 73), head `f9e7685b` or later, in sync with origin. It holds `BigDataSet-Dec01/` and the pilot code. The crux record closing task t403 (`cruxvault/tasks/t403_rewrite_the_epi4d_build_plan_to_fit.md`, `cruxvault/TASKHUB.md`) was committed with this handoff.
- **Pilot on Solar:** every job finished; nothing is queued (`sacct` 2026-12-04). Outputs: `cs-venus-03:/localscratch/mfa76/epi4d_pilot/` (`out/`, `work/`, `logs/`). The pilot's close-out was not done:
  1. run `collect.py` and `verify_gate.py` on `cs-venus-03` through `srun -A compbio-lab -w cs-venus-03`;
  2. run the transfer test of the pilot output to Nibi `/scratch` and measure the rate;
  3. compare our filtered read counts with ENCODE's (`pilot/encode_filtered_counts.tsv`), per pipeline version (this decides the base-view source, `PLAN.md` section 2 step 4);
  4. fill `PILOT.md` (it still says "RUN IN PROGRESS"), commit and push on the spec branch.
- **Known pilot results:** gate (b) (extended counts against MACS2 pileup) passed with 0 differing bins on ENCSR000AMI (123,530,780 bins); earlier builds passed too (read `verify_gate.py` output for the full list).
- **Build:** not started; no build branch, task or code exists yet.

## 8. Definition of done

1. `PILOT.md` filled from `collect.py` and `verify_gate.py` output, committed.
2. The catalogue tables, similarity groups and frozen split exist (`DESIGN.md` sections 1 and 6), with their sha256 in a manifest.
3. The canary passed the PI checkpoint (`PLAN.md` section 3).
4. All 5,420 measurements are built or set aside with a logged reason; `epi4d verify` passes on the consolidated store on Nibi `/scratch`; every file's sha256 matches the manifest.
5. Every decision is in `BigDataSet-Dec01/DECISIONS.md`; job ids are in a ledger under `BigDataSet-Dec01/`; the build PR is open for the PI.
6. A final deck reports what was built, in CAM terms, with the gate results and the measured cost.

## 9. Working rules, stop conditions and what to report

- **Context.** Autocompact is at 400k tokens. Keep the run state on disk in `BigDataSet-Dec01/run_state/` (`STATE.md`: where we are and what is next; `JOBS.tsv`: every job id, cluster, purpose, status; `LOG.md`: dated events). Rewrite `STATE.md` at each milestone and before a compaction. Keep file dumps and job logs inside subagents; take back only their conclusions.
- **Decisions.** Record every decision, silent or asked, in `BigDataSet-Dec01/DECISIONS.md` as it is made: the choice, the options, the reason, the date.
- **What reaches the PI.** Only (1) a strategic fork (scope, data, the split, a headline method or metric, a large change of cost or schedule), (2) a security issue, (3) a cluster issue (tunnel down, quota, fair share, an admin notice), and (4) the checkpoints: the go to build, and the canary checkpoint. Ask with `AskUserQuestion` in the alacarte style. Decide all implementation details yourself and log them.
- **Stop and ask** when: the go is needed; a gate or an emulation gate fails for a whole stratum; measured cost exceeds 1.5x of `PLAN.md`; the schedule passes the 2-week cap; a quota or allocation blocks the build.
- **Report** at each milestone as a table: task, % done, what is left, blocker, ETA, pending on the PI. The final report gives the CAM size built, the gate results, the measured cost against the plan, and the location of the store and manifest.
