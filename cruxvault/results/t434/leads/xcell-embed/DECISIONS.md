# Decisions of the cell-type embedding probe

Each entry: the choice, the options, the reason, the date. Entries 1 to 3 were written before any
result existed.

1. **2026-12-18. The yardstick, the rules and the decision rule, copied unchanged from the design
   (`origin/exp/t434-lead-xcell-design`, `DESIGN.md`, sections 3.1 and 3.2), before any result.**

   Yardstick V (validation): "43 experiments, pilot chromosomes, same code path as the baseline.
   Statistic: the per-experiment paired difference, arm minus baseline with the same seed, of (1)
   the correlation of the rendered track and (2) the log of squared error over variance."

   Rules: "A gain on V or Z counts when the mean paired difference is above 2 SE over experiments
   and above the largest value of the same statistic between two baseline seeds (seeds 0, 1 and 2
   give three pairs). The board mean of one seed is not used: its seed spread is about 0.03."
   "One seed gives a direction. The landing arm alone gets three seeds and the genome-wide board."

   Decision rule for this run: "If the embedding arm shows a gain on V (all 43, or the 21
   experiments in rich cell types) and the gain disappears with the unknown row: the upper half is
   alive; run round 2, upper half. If the gain stays with the unknown row: it is not cell-type
   information; count it as a step-0 change. If there is no gain: prune steps 3 to 5 and stay in
   steps 0 to 2. The pruning rests on one assumption that I state: an inferred or fitted
   representation cannot beat a jointly trained lookup on the lookup's own cell types."

   My reading of two points that the text leaves open, fixed now. (a) "Above the largest value
   between two baseline seeds" compares the mean paired difference of the arm with the largest
   absolute mean paired difference over the three seed pairs, on the same experiments. (b) "The
   gain disappears with the unknown row" means that the unknown-row model does not pass the same
   two tests against the baseline.

2. **2026-12-18. Arm configuration: the baseline configuration plus three keys.**
   `cell_embedding: true`, `n_cells: 51`, `cell_state_dropout: 0.1` (`config_cell_embedding.json`).
   51 is the count of training cell types in the measurement table on Fir (my count; all 26
   validation cell types are among them). Options for the dropout: 0.1 (the arm's default) or
   another value. Chose 0.1: the brief asks for the existing arm, and no value may be chosen on
   validation. No code changed. The embedding of the window's cell type gives a scale and a shift
   of the covariate embedding on the input side and on the output side
   (`tools/minicandi/contract.py`, `build_extras`; `tools/minicandi/extra_inputs.py`, `CellState`).
   Row 0 is the unknown row; training sends 10% of windows to it.

3. **2026-12-18. Scoring footprint: chr8 and chr21, not all three pilot chromosomes.** Options:
   (a) chr1, chr8 and chr21 for the arm with its own rows and with the unknown row: 86 prediction
   tasks of about 30 minutes on 2 CPUs on record, so about 129 CPU-h of reservation at a 45-minute
   limit; with the training reservation this passes the cap of 175 CPU-h. (b) a window sample of
   count predictions (the masking lead's tool): cheap, but it is not the rendered track of the
   yardstick. (c) chr8 and chr21 (7.67 of the 17.63 million bins), the same core prediction and
   rendering code as the stored baseline cores of seeds 0, 1 and 2, which then cost nothing.
   Chose (c): it keeps the yardstick's measure and the baseline's code path inside the cap. The
   baseline seeds are scored on the same two chromosomes from their stored cores.

4. **2026-12-18. A new kit, no reuse of another lead's kit.** The worktree went to Fir as its own
   kit. The baseline cores were predicted with an older kit whose `dataset.py`, `core.py` and
   `recipe.py` differ from the present files (MD5), so the smoke job predicts one baseline track on
   chr21 with the new kit and compares it with the stored core.

5. **2026-12-18. Smoke job: one job of 12 CPUs and 30 minutes (6 CPU-h), target H3K9ac in a rich
   cell type.** It trained 300 steps with the embedding, made the unknown-row copy, predicted the
   target on chr21 with the own row and with the unknown row, predicted the same target with the
   unchanged seed 0 and the new kit, and ran `smoke_check.py`. It finished in 29 min 35 s; the
   training start-up alone took 14 minutes (the baseline's did too: 5 h 29 min of job against
   5 h 17 min of training). A second job of 2 CPUs and 12 minutes (0.4 CPU-h) was submitted to
   finish the checks because the first job looked likely to hit its limit; it did not hit it, so
   the second job only repeats the check.

6. **2026-12-18. Smoke result: pass (`smoke_check.json`).** The flag runs with the measurement
   head with no code change. The model has 1,009,423 parameters (baseline 993,615; the 15,808 new
   ones are the 52 x 64 embedding table and the map to the scale and shift). The parameter budget
   of 1,000,000 in the configuration is checked before the embedding is built, so the run is not
   refused; the arm is 1.6% larger than the baseline. The loss of step 1 equals the baseline seed
   0 loss to the last digit (1.1745712757110596) and the loss of step 50 agrees to four decimals,
   so the arm starts as the baseline and sees the same batches: the comparison with seed 0 is
   paired in initial weights and in data order. The validation cell type maps to row 23; the
   unknown-row copy gives a different core (log correlation 0.991 after 300 steps). The baseline
   core predicted with the new kit equals the stored core exactly (largest difference 0.0), so the
   stored baseline cores of seeds 0, 1 and 2 are on the same code path as the arm.

7. **2026-12-18. Full-run reservation: training 12 CPUs, 48000M, 8 h (96 CPU-h); predictions 2
   CPUs, 22 minutes a task (63 CPU-h for 86 tasks); scoring 2.7; the unknown-row copy 0.3.**
   Options for training: 7 h (84) or 8 h (96). The smoke ran 1.36 s a step on its node, which is
   7.6 h for 20,000 steps; the baseline seeds ran 0.36 to 0.95 s a step. Chose 8 h, as the brief
   allows. A prediction task of chr8 and chr21 is about 14 minutes on record (680 s of prediction
   at 2 CPUs plus the start-up). Total with the smoke jobs: 168.4 of 175 CPU-h
   (`submit_full.sh`). The node exclusions are those of the baseline runs plus the two nodes that
   were slow today.

8. **2026-12-18. The full chain was not submitted: the session's permission check refused the
   submission command.** The command was `bash submit_full.sh` (five `sbatch` calls on Fir over
   ssh). No part of it ran. I did not retry it by another route. The parent agent or the PI must
   run it or allow it.

9. **2026-12-19. The PI ran `bash submit_full.sh`; the chain finished and was verified from its
   files before any table was built.** Training: `DONE` holds 160000, no `CAPPED`, `run.json` has
   `done: true`, 20,000 steps, 5 h 9 min of training on one node, no resume. The audit of the run
   passed (every embedding row was trained; the least-used row had 3.8% of windows). 43 finished
   cores with the own row, 43 with the unknown row, 43 score files, each with all five variants.
   Used: about 112 CPU-h of 168.4 reserved (`sacct` elapsed times).

10. **2026-12-19. The verdict uses only the two sets that the rule names (all 43, the 21
    rich-cell experiments) and the two measures of the yardstick.** `analyze.py` also prints mark
    groups, the other 22 experiments and four secondary measures. These are reported as
    exploratory, because 14 subsets by 2 measures by 3 contrasts give 84 tests and the rule was
    written for two sets.
