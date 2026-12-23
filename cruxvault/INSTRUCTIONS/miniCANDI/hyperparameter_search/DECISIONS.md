# Decisions of the hyperparameter search lead

Each entry: the choice, the options, the reason, the date. The PI's rulings of 2026-12-19 are
inputs, not entries: gated access for the Gemini agents; model code and scores may go to the
external models; the winner is selected on the validation experiments; about 500 CPU-h.

1. **2026-12-19. Search space: 25 keys in `space.json`; three of them needed new code.**
   Options: only the keys that the config already reads (22 keys), or also keys for the
   transformer depth, the head count and the convolution kernel, which were constants.
   Chose to add `n_attn_layers`, `n_heads` and `conv_kernel` to `tools/minicandi/rungs/unet.py`
   behind defaults that equal the constants. Reason: depth of the transformer and the kernel are
   the two capacity questions that the earlier tuning could not ask. Test:
   `tests/test_minicandi_hpo_keys.py` (the default model equals the reference recorded before any
   tuning key existed: 993,599 parameters at 64 bins, and the same output sums). The kernel key
   acts on the signal tower and the decoder only; the sequence tower keeps kernel 5.

2. **2026-12-19. Keys left out of the space.** The window length (`context_bins`: it changes the
   cost per window and the prediction path), every sequence (DNA) setting and every cross-cell
   input setting (two other leads change them), the output head, the coarse-scale loss (another
   lead found that it damages the 25 bp prediction), `n_heads = 8` (it does not divide the
   bottleneck width at most widths), `n_levels = 2` (cost), reverse-complement augmentation
   (sequence side).

3. **2026-12-19. Ceilings.** Parameter count at most 1,490,422 (1.5 x 993,615) and at least
   300,000. Forward cost of one window at most 1.5 x the base, measured by the gate with the
   floating-point-operation counter of torch on one synthetic window of 256 bins. The number of
   training windows is fixed by the gate, so the cost ratio is the training-compute ratio.

4. **2026-12-19. The gate builds the model on the laptop for each request.** Options: trust the
   requested budget, or build the model (no data) and count. Chose to build: the count and the
   cost are then facts, and a combination that the model code refuses is rejected before a job
   exists.

5. **2026-12-19. One job per trial: training, prediction and scoring in one job.** Options: a
   training job plus an array of 43 prediction tasks (14.3 CPU-h of reservation for the array
   alone, on the record of the coarse-loss lead), or one job that predicts the 43 experiments in
   one process. Chose one job: lower reservation, and one torch import per phase per job, so
   eight trials in parallel stay under the limit of 12 parallel torch tasks.

6. **2026-12-19. Proxy score = mean over the four mark groups of the mean Pearson correlation of
   the rendered 25 bp track with the observed track, chr21, model alone.** Options: the mean over
   the 43 experiments (it weights the groups by their experiment counts), the projected board
   score (it needs the frozen scorer and the rival entries for every trial), or the group-balanced
   mean. Chose the group-balanced mean correlation: it is cheap, it does not let the sharp active
   marks (the largest group) decide alone, and correlation is free of the height shifts that
   moved the squared error by 0.25 log units between seeds in the cell-type embedding lead. The
   squared error is reported per group beside it and is a guard in the full-run rule.

7. **2026-12-19. The agents may read outside their folder; the brief tells them not to.** The
   wrapper script lets a Gemini agent read files outside its workspace (it blocks a list of
   private paths). I did not change the wrapper. Each agent folder holds only the brief, the
   space, the architecture file, nine code files and the score tables.

8. **2026-12-19. The Gemini agent kit is unused.** The PI ordered the search to run on Sonnet
   inside Claude Code, with no Gemini agent and no other external model. The files in `agent_kit/`
   and `make_agent_folders.sh` stay in the folder as a record. Nothing in them runs. The gate
   (`gate.py`) is kept: one Sonnet agent writes the trial requests, and the gate validates them,
   reserves the CPU-h and submits.

9. **2026-12-19. Review of the inherited gate and code (Sonnet lead).** Read in full: `gate.py`,
   `space.json`, `job.sh`, `score_trial.py`, and the diff of the three model keys. Reran
   `gate.py selftest` (22 cases, all pass: unknown key, wrong type, out of range, shell
   characters, over budget, duplicate). Reran the model tests: 13 in `test_minicandi_hpo_keys.py`
   and 389 in the rung, golden, recipe, film and head tests, all pass, so a config with the new
   keys absent builds the base model.

10. **2026-12-19. Proxy 2,500 steps; trial prediction in 3 processes x 2 threads.** Options: 5,000-step proxy (about 8 trials), 2,500 steps (11 to 13 trials). Chose 2,500 for trial count. Prediction layout change gives identical cores (max difference 0 on a tested track) and cut prediction from 5,300 to 2,700 s.

11. **2026-12-19. Squared-error guard changed after round 1 scores were seen** (Amendment 1 in RESULT.md): raw one-run squared error no longer blocks; the height-matched value log(1 - r^2) does. Reason: the height-shift diagnosis. Both readings are reported.

12. **2026-12-19. Reruns of timed-out trials use the exact training resume**, under new job names, with five slow nodes excluded; cap 545 CPU-h.

13. **2026-12-20. Rule 2 read as the four mark-group means over 32 of the 43 experiments.** Clause 1 of the full-run rule says 43 experiments, clause 2 says four mark-group means; 11 experiments sit in a fifth group ("other acetylation / H2A.Z") and enter no mark group. Options: the four-group mean (what `analyze.py` and `gate.py` implement, and the source of every earlier proxy number), a five-group mean, or a flat mean over 43. I took the four-group mean because it is the pre-committed code and the literal text of clause 2. All three are reported in RESULT.md; the flat mean is the only one that would flip the verdict, and substituting it would be substituting a metric, which the rule forbids.

14. **2026-12-20. Amendment 1 applied unchanged after the determinism result.** The byte-identical control retrain falsifies rerun drift at a fixed seed, which was one motivation for the amendment, but not across-seed height drift, which is the form the amendment's seed-SD threshold uses (base median best slopes 1.0082, 0.7707, 0.9292). I did not loosen or tighten the threshold. I did change how the raw figure is read: the candidate's low slope is a reproducible property of the configuration, so the raw worsening counts against the setting rather than being dismissed as noise. Changing the amendment is the PI's call.
