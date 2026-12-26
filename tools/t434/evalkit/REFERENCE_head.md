# Evalkit reference table: the plain pilot model on the validation ruler (2026-12-25)

Every number here is a pilot number: 1-million-parameter models trained on 64,000 windows of chr1, scored on 200 fixed regions of chr21 (409,600 bins of 25 bp; 406,400 kept after the masks), 45 validation targets, dataset version `eic_v1_7_acc34of34`. No blind file was read. It is not a board number.
Score files: `/project/compbio-lab/mfa76/explore/evalkit/out/` (plain seeds and the twice-the-windows pair) and `refs/` (references). This file is rebuilt by `make_reference.sh`.

## 1. Entries

- Plain model: `t434_iter/runs/c1_base/seed{0,1}` (files `plain_s0`, `plain_s1`) and `gaze3/arms/runs/plain/seed{2,3,4}` (files `plain_s2` to `plain_s4`; trained by the sister line with the same recipe). Seed 5 was not finished when this table was made.
- Known effect, as a yardstick: the plain model with twice the training windows, `t434_iter/runs/c1_base2x/seed{0,1}`.
- Reference "average of training (signal)": per assay, the per-bin mean of the challenge's training bigWigs (the round-1 Average baseline of the challenge). It has no count measures.
- "Observed counts through the transform" is not ranked: it reads the target. It shows the cost of the transform and of the processing gap between our counts and the 2019 truth.
- Not on Solar, so not in any table: Avocado or any other entrant's validation prediction, and the paper's round-1 validation leaderboard (Additional file 6).

How to read section 2: "paired se" is the standard error over the 45 targets of the per-target difference between two plain seeds, averaged over the seed pairs. "Resolution, 1 vs 1" is twice that: one checkpoint against one checkpoint cannot show a smaller difference. With k seeds on each side the resolution is that figure divided by the square root of k. The six mse measures are read as ln(value) per target, so 0.01 is 1%.
