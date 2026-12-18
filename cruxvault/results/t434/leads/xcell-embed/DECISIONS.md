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
