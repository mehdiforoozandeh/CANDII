# Handoff 2026-12-19: finalize the miniCANDI challenge recipe (task t434)

Written by the previous main agent (Fable) for a new main session on Opus. The previous session
is stopped; every remaining item below is yours. `t434` is the crux task id of this run.
Do not put task ids, decision codes (`D139`), job ids, cell line short names or experiment
accessions in text the PI reads; a stop hook checks replies against `.longrun/GLOSSARY.md`.

## 1. Goal
Finish the tests the PI ordered, walk the PI through every remaining recipe choice, put the
chosen recipe into code, and produce the final EIC leaderboard results (validation, the 2019
blind board, the corrected blind board, the imputation-correction-calibration board).

## 2. Read these first, in order
Worktree root (work here; shell is zsh):
`/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe`
1. `.longrun/STATE.md` : the state page, rewritten 2026-12-19 evening. Candidate recipe, tests, owed items.
2. `.longrun/DECISIONS.md` : decisions in force (cap 10 KB; when it nears the cap, move old rows to `.longrun/LOG.md`). Rows D136 to D139 are today's.
3. `.longrun/GOALS.md` : requirements ledger, rows G1 to G34.
4. `cruxvault/INSTRUCTIONS/miniCANDI/README.md` : the PI's entry point, status table of the tests.
5. `cruxvault/results/t434/leads/COMMON.md` : rules every lead agent follows (Fir, ledgers, job names).
6. `HANDOFF_2026-12-17_final-recipe.md` (worktree root) : the earlier handoff with the PI's verbatim constraints.
7. Each lead's `RESULT.md` on its branch (section 7 lists them).
8. Project `CLAUDE.md` and `~/.claude/CLAUDE.md` : response format (Simplified Technical English, "What I need from you" block), supervisor rule.

## 3. Settled decisions, do not reopen
- 2026-12-18, PI: no calibration or recipe step fitted on the scored (target) experiments. The model itself must give calibrated output.
- 2026-12-19, PI: the architecture deck `cruxvault/presentations/t434-minicandi-architecture/` is the standing reference; update it with every recipe change; it is the source for the paper's Methods.
- 2026-12-19, PI: `cruxvault/INSTRUCTIONS/miniCANDI/` is the PI's entry point; refresh it at each result.
- 2026-12-19, PI: blind registration is HELD until the PI lifts it. The PI will first do an option walk (the `alacarte` skill) over all remaining choices.
- 2026-12-19, PI: the hyperparameter search runs on Sonnet, with no external model (no Gemini).
- 2026-12-19, PI: shrinkage rule and blend form are decided at the option walk, not before.
- 2026-12-19, agent: a squared error from ONE training run is read with heights matched, or with the best slope beside it; a raw one-run squared error decides nothing (peak height varies 26% to 47% between runs at equal loss).
- 2026-12-19, results, final: sequence encoder redesign = no value; cross-cell statistics inputs = no value and the ridge regression stays; coarse-scale loss = no recipe change; paired-end fold = both blend forms help correlation.
- 2026-12-19, agent: the search gets ONE full-length run (1.4 million parameters, learning rate 0.002), not two. A second seed, a second setting or chr1 scoring is a PI question after its result.
- PI limit on compute: 9,000 CPU-h in total. Pilot chromosomes for exploration: chr1, chr8, chr21.

## 4. Verify yourself before trusting
- The full-length search run. On Fir: `sacct -j 11821343,11821348,11821353 -X -o JobID,JobName,State,Elapsed,NodeList`. When I last looked (2026-12-19), the scoring job 11821353 was RUNNING, which implies training and the resume job ended. Expected files in `/scratch/mforooz/t434/leads/hpo/`: `runs/r2_1_full/seed0/DONE`, `score/r2_1_full__s0.tsv` and `score/base_full__s0.tsv`, `__s1`, `__s2` (44 lines each), `score/r2_1_full.run.json`; no "PREDICT FAILED" in `logs/*full*`. The win rule is in the hpo lead's `RESULT.md`, section "Full run: the decision", committed before scores.
- Every number in STATE.md and in section 3 came from lead agents' reports. Check a number in the lead's `RESULT.md` or tables before you quote it to the PI.
- The candidate recipe is NOT in code: `tools/t434/fusion.py` still has model share 0.625 and no mean match; the validation branch of `tools/t434/recipe.py` has no tag cap; `cruxvault/results/t434/recipe/recipe_v1.json` is the old registered recipe. Read the code.
- Whether the candidate predicts the two DNase-seq validation experiments with the model or with a fill: unsettled; read the board files before the option walk.
- Whether the low level of the stored blind ridge regressions comes from the defective training library: unchecked.
- `tests/test_minicandi_recipe_keys.py::test_defaults_are_bit_identical_to_the_tree_before` fails on the unchanged tree too (two agents reported it; I did not check on `origin/main`).
- An earlier collect job of the blend-fix lead (Fir job 11651676) was never verified.
- Budget: main ledger about 5,073 CPU-h; lead ledgers are in each lead worktree's `JOBS.tsv`. Recompute before a large submit.

## 5. Never do
- Never merge into main or push to main. Pull request 88 (draft, branch `exp/t434-final-recipe`) is the PI's to merge.
- Never force-push, delete or overwrite without showing the PI the change first.
- Never authenticate for the PI. On ssh exit 69, tell the PI to run `hpc up <cluster>` and wait.
- Never run the blind set on Fir (it finishes on Nibi), and never on both clusters at once.
- Never rebuild the blind tables, the evaluation set or the freeze file. Never clear the ensemble output folder. Never mint a registration; the PI registers.
- Never score `/scratch/mforooz/t434/icc_recipe/ens3_calibrated_nb`.
- Never delete anything on Nibi scratch to make room; report a quota error. Never write under `/scratch/maxwl/` (the PI's supervisor's tree, read-only).
- Never resubmit a job name already in a `JOBS.tsv`. Logged Fir jobs of the full-length search run, never resubmit: 11821343 (training), 11821348 (resume), 11821353 (prediction and scoring).
- Never poll a scheduler in a loop; check a job once per step.
- Never do an action for a subagent that a permission or safety system blocked; tell the PI.
- Do not commit these files (another process owns them): `GLOSSARY.md`, `pi_phrases.txt`, `pi_vocab.txt`, `term_counts.json`, `log/` under the longrun folder. Scope every `git add`.
- Never start a retrain, a new board row or a new metric without the PI (the search's one full run is already started).

## 6. Traps
- Opus 5.5 subagents were stopped by a `[bio]` safeguard three times on this project (2026-12-18 and 2026-12-19). If it stops you or your agents, do not retry in a loop; tell the PI. The PI's rule was Fable for write/run agents; the PI is now short on Fable tokens, so ask which model to use for an agent that writes or runs (Sonnet for read-only work).
- Agents cannot hold long waits. The main agent holds each wait in the background and resumes the agent: `ssh -o BatchMode=yes -o ServerAliveInterval=60 fir "cd <scratch> && sbatch --wait --account=def-maxwl --gres=none --time=0:02:00 --mem=500M --job-name=t434_main_wait_<new name> --dependency=afterany:<ids> --output=/dev/null --wrap true >/dev/null 2>&1; sacct ..."`. A job behind `afterok` never starts if its parent fails; check the reason before waiting on it.
- Fir node speed varies up to 2.8 times; nodes fc30556, fc30557, fc30603, fc30567, fc30607 were slow, fc30606 and fc30625 are bad. Size time limits for a slow node. Fir: `--account=def-maxwl --gres=none`, 4000M per CPU, at most 12 parallel torch imports.
- A short training trial favors settings that learn faster; test a "win" at a longer length before a full run.
- The deck cannot be moved: `build_deck.py` has a hard path. The miniCANDI folder holds a copy; refresh with `zsh cruxvault/INSTRUCTIONS/miniCANDI/sync.sh`, edit the README status table, scoped add, commit, push, then `rsync -a --delete cruxvault/INSTRUCTIONS/miniCANDI/ "/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/cruxvault/INSTRUCTIONS/miniCANDI/"`.
- Environment: `export PYTHONPATH=$PWD/src:$PWD PATH=/Users/mforooz/miniforge3/envs/candii/bin:$PATH`. Model code is in `tools/minicandi/`, not `src/candi/`.
- Words the stop hook rejected in PI text: "allowlist", "resumable"; say them in plain words.

## 7. State (checked 2026-12-19 with git fetch, gh, ls, squeue)
- Main branch of the run: `exp/t434-final-recipe`, head `a8579738` before this handoff commit, pushed; draft pull request 88, open.
- Lead branches on origin (none merged into `exp/t434-final-recipe`), each with a worktree under `/Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t434-<slug>` and results in `cruxvault/results/t434/leads/<slug>/`:
  `exp/t434-lead-pe-fold` 387c38a7 (final), `exp/t434-lead-coarse-loss` 77c5833a (final), `exp/t434-lead-xcell-stats` f2e1d87f (final), `exp/t434-lead-dna-encoder` c63a0ea9 (final), `exp/t434-lead-height-shift` eceeb8d4 (final; `DIAGNOSIS.md`), `exp/t434-lead-hpo` f447e161 (search; in progress).
- Running on Fir: 11821353 `t434_hpo_fullscore_r2_1_s0` (prediction and scoring of the full-length search run). Nothing else of this run is in the queue.
- No background agent or process of the previous session is running. The search agent (Sonnet) is idle; start a new Sonnet agent in worktree `t434-hpo` and tell it to read its `RESULT.md`, `JOBS.tsv` and `sacct`, apply the pre-written rule, verify the headline by a second route, and write the final report. Search budget: 514.3 of 545 CPU-h reserved.
- Uncommitted in the worktree: only the files named in section 5 and `cruxvault/presentations/.DS_Store`.

## 8. Remaining items, in order (all yours)
1. Read the full-length search result against its rule; report to the PI; update the README status row.
2. Update the architecture deck (slide 25 "open choices", slide 24) with today's results: paired-end fold, coarse-scale loss, sequence encoder, cross-cell statistics, search, peak-height variation, blend-form question. Rebuild with `build_deck.py`; `crux deck --verify index.html --strict` must pass.
3. Option walk with the PI (`alacarte`, one fork per question, recommendation first): control retrain; blend form; shrinkage rule; search setting (adopt or not, second seed); coarse-loss follow-ups; DNase-seq validation item.
4. Put the chosen recipe into `tools/t434/recipe.py` and `fusion.py`; refit model share and shrinkage on capped renderings; refit blind ridge regressions on Nibi without the defective library.
5. Only when the PI lifts the hold: `bash slurm/t434/submit_blind.sh blind1 entry`, collect, registration update (`cruxvault/results/t434/prereg/PREREG.md`), on Nibi.
6. Record hygiene: crux tasks and findings for lead results; merge lead branches into `exp/t434-final-recipe` (merge, never main); restamp board rows from `cruxvault/results/t434/icc/ROW_LABELS.md`; mark D88 and D102 superseded if still listed; tell the PI the Fir notes-mirror pointer in project `CLAUDE.md` is stale (do not edit main).

## 9. Open asks to the PI (repeat in full in every reply until answered)
(i) One control retrain of the unchanged model (about 80 CPU-h used, 128 reserved): yes or no. Recommended: yes.
(ii) Blend form, mean-matched or plain, one form for all targets (option walk). Recommended: mean-matched, with ridges refitted.
(iii) Shrinkage rule: training-fitted factors (0.2415 on the validation board), none (0.2089), or a test on training libraries first (option walk). Recommended: training-fitted factors.

## 10. Definition of done
- `tools/t434/recipe.py` and `fusion.py` hold the recipe the PI chose; `pytest tests/ -q` passes except the one known failure; `python tools/leaderboard.py check` passes.
- Rows for the final recipe are stamped on all four boards, the blind ones after the PI lifts the hold.
- The deck verifies and matches the final recipe; the miniCANDI folder is refreshed; STATE.md, GOALS.md and DECISIONS.md are current; everything is pushed on `exp/t434-final-recipe`.

## 11. Stop condition and what to report
Stop and ask the PI at: a retrain, a new metric or board row, a contradiction with a decision in force, the compute limit, any blind-set action, a model-safeguard stop. Decide everything else and log it in `.longrun/DECISIONS.md` (choice, options, reason, date). Final report: the four board ranks with noise floors, the recipe as finalized, what was not verified, branch and job state.
