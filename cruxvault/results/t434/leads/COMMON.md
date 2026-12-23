# Common rules for the eight lead agents (2026-12-18)

The PI chose eight leads from the room-for-improvement deck. Each lead has one agent. This file
holds the rules that all eight share. Your own brief names your lead, your slug, and your compute cap.

## Read first
In the main worktree `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe`
(call it MAIN): `CLAUDE.md`, `HANDOFF_2026-12-17_final-recipe.md`, `.longrun/STATE.md`,
`.longrun/DECISIONS.md`, `cruxvault/results/t434/room_diag/ROOM.md`,
`cruxvault/results/t434/calibration_diag/DIAGNOSIS.md`,
`cruxvault/results/t434/broad_marks_research/RESEARCH.md` (it has two known errors: the model DOES
receive the mean of the target assay over other training cell types, and its context is 25.6 kb),
`cruxvault/results/t434/recipe/recipe_v1.json`.
Memory notes at `/Users/mforooz/.claude/projects/-Users-mforooz-Desktop-research-libbrechteam-sfu-CANDII/memory/`:
read `MEMORY.md` and every note on Fir, SLURM, sbatch, rsync, the python env, pilot chromosomes,
the chr21 prefix, fair training data, and post-calibration. Load the skills `slurm-hpc` and
`hpc-workspace` before the first cluster command.

## Facts (verify from files before you rely on one)
- Model run `base_mm_nd_trainonly`, seeds 0, 1, 2: 993,615 parameters, 1,024 bins of 25 bp
  (25.6 kb), 160,000 training windows, about 63 CPU-h per training run on 12 CPUs. Run folder on
  Fir: `/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed{0,1,2}` (`run.json`
  holds the exact config and command). One seed trained and scored on the pilot chromosomes costs
  about 110 CPU-h.
- Validation board, genome-wide, 45 experiments, 11 entries, lower is better. By model share in the
  blend with the neighbour-cell ridge regression: 1.0 (model alone) 0.2926, 0.625 0.2683,
  0.25 0.2539, 0 (regression alone) 0.2604. Best rival about 0.269. Noise from resampling
  chromosomes: about 0.005. Boards: `cruxvault/results/t434/capsweep/boards_w/`.
- Scoring a rendered target with the frozen scorer on Fir: see `slurm/t434/capsweep_job.sh` and
  `slurm/t434/submit_capsweep.sh`. Rendering: `tools/t434/recipe.py`. Blend: `tools/t434/fusion.py`.
- Pilot chromosomes: chr1, chr8, chr21. Earlier pilot results: `cruxvault/results/t434/valpilot/`.
  Never subsample chr21 by prefix: its first windows are all zero.
- The pilot board's agreement with the genome-wide board is NOT established. Always score a
  baseline (the unchanged model) on the same pilot board, same code path, beside your arm.

## PI rules in force
- Training uses ENCODE Imputation Challenge training data only. Validation experiments are for
  scoring only: never fit on them, never choose a hyperparameter on them.
- No calibration fitted on the scored experiments. Calibration must come from the model.
- No blind data: nothing under `blind1` or `prereg`, no MOESM2 or MOESM4 tracks.
- Do not change the frozen recipe, stamp a board row, or touch the registration. A recipe change is
  a proposal in your report; the PI registers it.
- One seed gives a direction, not a measured gain. Say so. A difference inside the noise is a tie.

## Your own worktree and branch
Eight agents write at once. Do not write in MAIN.
```
cd "/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe"
git fetch origin
git worktree add "/Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t434-<slug>" -b exp/t434-lead-<slug> origin/exp/t434-final-recipe
```
Work only there. `export PYTHONPATH=$PWD/src:$PWD PATH=/Users/mforooz/miniforge3/envs/candii/bin:$PATH`
in every command (zsh; the env has no matplotlib). Push your branch at creation
(`git push -u origin exp/t434-lead-<slug>`) and after every milestone. Scoped `git add` only; never
`-A`, never stash, never reset, never force-push, never merge into another branch, never open or
merge a pull request. Commit messages end with
`Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>` (or your own model name). The parent
agent merges your branch.

## Cluster
- Fir only. `ssh -o BatchMode=yes fir`, `rsync -e 'ssh -o BatchMode=yes'`. Exit 69 or 255 means the
  tunnel is down: stop, report, never authenticate.
- `--account=def-maxwl`, CPU jobs `--gres=none`, at most 4000M per CPU, `--mem` in the header.
  Training ran on 12 CPUs without a GPU; do the same unless the run record says otherwise.
- At most 12 parallel tasks that import torch from the shared environment.
- Your compute cap is in your brief and is hard: reserved time (tasks x CPUs x time limit) counts,
  not used time. The budget gate in your worktree does not see the other agents, so the cap is the
  rule. Record every job in `cruxvault/results/t434/leads/<slug>/JOBS.tsv` (header:
  `name	cluster	job_id	array	cpus	time_limit	cpu_h_cap	submitted_utc`). Never reuse a job name.
  Prefix every job name with `t434_<slug>_`.
- Check a job once per step, never in a loop. No heavy work on a login node.
- Code goes to Fir as a kit with a NEW id: `tools/onion_kit/push_kit.sh --cluster fir T434L<SLUG>`
  from your worktree (about 8 minutes), or run self-contained scripts from your scratch folder.
- Write only under `/scratch/mforooz/t434/leads/<slug>` on Fir. Every existing store, run folder,
  score folder and the frozen scorer are read-only. Never delete on scratch to make room; report a
  quota error.
- No dataset comes to the laptop. Only small tables, each under 1 MB.

## Code
New files only where possible. A change to existing model or training code must be behind a flag
that is off by default, so that the unchanged configuration stays bit-exact; add a test under
`tests/` and run `pytest tests/ -q` for the files you touched. No new dependency.

## Deliverable
`cruxvault/results/t434/leads/<slug>/RESULT.md` in your worktree, plus scripts, small tables and
`DECISIONS.md` (each choice you made: the choice, the options, the reason, the date).
RESULT.md order: (1) the answer in three sentences; (2) the comparison table with noise beside
every difference and the baseline on the same board; (3) the breakdown by mark group (sharp active,
broad active, repressive, accessibility) where it applies; (4) what this means for the recipe or
the model, as a proposal; (5) ranked next steps with cost; (6) what you could not determine.
Plain full sentences, US spelling, no em-dashes. Define each term on first use. No internal task
ids, decision codes, kit ids, or challenge track identifiers (the C..M.. codes) in the prose; name
assays, cell types and measures in words. Every number comes from a file or script that you name.
Verify the headline claim by a second route before you return. If you are blocked, or the first
real comparison is in, return with what you have.

Return to the parent: the answer, the table, the proposal, next steps, CPU-h reserved and used,
branch name and last commit, jobs still running, and what is unverified.
