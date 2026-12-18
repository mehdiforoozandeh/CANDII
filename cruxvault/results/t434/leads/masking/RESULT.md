# Lead: the training mask against the scored task

Status on 2026-12-18: step 1 (no training) is complete. Step 2 (one seed with a changed mask) is
training on Fir at about a third of the expected speed, and it is on course to hit its time limit
near 46% of the steps (section 2b). No step 2 score exists.

Terms. A **rich cell type** is a cell type with more than 12 training assays. The **board task** is
the prediction of one hidden assay of a cell type with every other assay visible. **Thinning** is
the removal of whole assays from the model's input at prediction time. The **core marks** are
H3K4me3, H3K4me1, H3K27ac, H3K27me3, H3K9me3, H3K36me3 and DNase-seq.

## 1. The answer

The mismatch is supported in part. In rich cell types the model's accuracy stops rising once half
of the other assays are visible, and for the broad active marks and H2A.Z it is higher with fewer
assays visible than with all of them (step 1, 21 validation experiments, seed 0). The step 2 run
that trains on the board task in a quarter of its windows is not scored yet, so no gain is measured.

## 2. The comparison

### 2a. Step 1: input thinning, no training

Method (`thin.py`, `thin_job.sh`, Fir job 11459964). The unchanged model, seed 0, predicted each of
the 21 validation experiments in rich cell types on the same 900 random windows of chr1, chr8 and
chr21 (25.6 kb each, the central 12.8 kb scored). The target was hidden in every case. The visible
set was: all other assays; a random 75%, 50% and 25% of them (4 random subsets each); the core
marks only; none. The control experiment and the cross-cell mean of the target assay were always
visible. The measures compare the model's own count prediction with the observed counts:
correlation of counts pooled to 800 bp (higher is better) and the negative binomial negative
log-likelihood per 25 bp bin (lower is better; it is the training objective). This is not the
board's measure: no signal conversion and no frozen scorer were used.

All 21 experiments (`thin_curve.tsv`, rows "all groups"). "Difference" is the level minus "all
visible", paired by experiment. "SE" is the standard error over the 21 experiments. "SD over
subsets" is the mean, over experiments, of the standard deviation over the 4 random subsets.

| visible assays | correlation at 800 bp | difference | SE | SD over subsets | experiments better than "all" | likelihood loss | difference | SE | experiments better than "all" |
|---|---|---|---|---|---|---|---|---|---|
| none (control and cross-cell mean only) | 0.762 | -0.071 | 0.023 | | 5 of 21 | 1.616 | +0.088 | 0.025 | 3 of 21 |
| core marks only | 0.814 | -0.019 | 0.012 | | 10 of 21 | 1.545 | +0.017 | 0.009 | 10 of 21 |
| 25% | 0.820 | -0.013 | 0.008 | 0.019 | 8 of 21 | 1.551 | +0.023 | 0.007 | 4 of 21 |
| 50% | 0.831 | -0.002 | 0.003 | 0.011 | 12 of 21 | 1.542 | +0.014 | 0.006 | 3 of 21 |
| 75% | 0.833 | +0.000 | 0.002 | 0.006 | 12 of 21 | 1.532 | +0.005 | 0.003 | 7 of 21 |
| all | 0.833 | | | | | 1.528 | | | |

Reading. The correlation rose from 0.762 to 0.831 between no assay and half of the assays. From
half to all it rose by 0.002, which is inside the SE (0.003) and inside the SD over subsets (0.011).
The likelihood loss still fell from half to all (0.014, SE 0.006), and from 75% to all by 0.005 (SE
0.003), which is a tie. So the second half of the visible assays adds nothing to the correlation
and a little to the likelihood. The correlation at 25 bp gave the same picture (`thin_curve.tsv`).

Second route for the headline (`thin_by_target.tsv`). Count, for each experiment, the level with
the best correlation at 800 bp: "all" was best for 6 of 21, the core marks for 6, none for 4, 50%
for 3, 25% for 1, 75% for 1. By the likelihood, "all" was best for 9 of 21. The record also holds an
earlier thinning result on validation targets (median correlation change -0.003, interval -0.009 to
+0.001, quoted in `../../room_diag/ROOM.md`), which agrees.

### 2b. Step 2: one seed with the leave-one mask

Not available yet, and the training job is on course to time out. After 59 minutes of training
it had done 1,450 of 20,000 steps: 2.4 s a step, against 0.38 to 1.05 s a step for the six base runs
(`sacct` elapsed times 2 h 6 min to 5 h 50 min) and 0.44 s for the 4x larger model of another lead
on the same night. At 2.4 s a step the run needs about 13.5 h; its limit is 6 h 15 min, so it will
stop near step 9,200. The cause is not determined. The changed mask adds at most about 8% of
reads per window, so it does not explain a factor of 3. The node (fc30558) also ran many prediction
tasks of other leads that read the same count tables, and another lead's training run was slow
too (1.5 s a step), so contention on the node or on the file system is the likely cause. The job
writes a checkpoint (`ckpt.pt`, `train_state.pt`) and `train.py` resumes from it, so a second job
with a new name can finish the run; it was not submitted (order of the parent agent). The two arm
scoring arrays wait on the job with `afterok` and will be cancelled if it times out.

The run is `runs/base_mm_nd_leave_one/seed0` under the lead's scratch folder on
Fir (job 11484584). The mask (`mask_scheme: leave_one`, `mask_loo_prob: 0.25`, off by default)
hides exactly one assay and shows all the others in a quarter of the training windows, and uses the
current mask in the other windows. The choice of a quarter was made on the training table only
(`mixture_choice.tsv`): it raises the share of board-task windows in rich cell types from 0.4% to
25%, and it lowers the hidden assays per window by 16% (2.78 to 2.34).

Scoring. Both models predict all 43 validation experiments with every other assay visible, on the
same 900 pilot-chromosome windows as step 1 (jobs 11489635, 11489636, 11489639).
`bash step2_collect.sh` fetches the rows and writes `step2_by_target.tsv` and `step2_summary.tsv`:
the difference per experiment, and by cell-type size (4 or fewer, 5 to 8, 9 to 12, more than 12
training assays) with the SE over experiments. One seed gives a direction, not a measured gain.

## 3. Breakdown by mark group (step 1)

Difference from "all visible" in the correlation at 800 bp, with the SE over experiments
(`thin_curve.tsv`). The rich cell types hold no accessibility experiment on the validation board.

| mark group | experiments | all visible | none | core marks | 25% | 50% | 75% |
|---|---|---|---|---|---|---|---|
| broad active | 5 | 0.737 | -0.003 (0.027) | +0.029 (0.009) | +0.012 (0.009) | +0.007 (0.003) | +0.006 (0.002) |
| sharp active | 4 | 0.891 | -0.028 (0.011) | -0.008 (0.015) | -0.014 (0.010) | -0.006 (0.007) | -0.004 (0.005) |
| repressive | 1 | 0.597 | -0.051 | -0.038 | -0.044 | -0.032 | -0.016 |
| other acetylation marks and H2A.Z | 11 | 0.876 | -0.119 (0.037) | -0.043 (0.018) | -0.020 (0.013) | -0.002 (0.004) | +0.000 (0.002) |

- **Broad active marks (5).** The model was better with fewer assays visible at every level, and for
  all 5 experiments with the core marks only (+0.029, SE 0.009) and with 75% (+0.006, SE 0.002).
  With no assay visible it equaled "all visible". The curve rises and then falls. This is the
  pattern that the mismatch predicts. The largest case is H3K36me3 in a cell type with 18 assays:
  0.872 with no assay visible against 0.809 with all.
- **H2A.Z (2 of the 11).** Both experiments were best with no assay visible (0.904 against 0.821 in
  the cell type with 25 assays; 0.862 against 0.824 in a cell type with 17). The visible assays
  lowered the accuracy.
- **Rare acetylation marks (9 of the 11).** The model used the visible assays: 0.70 to 0.80 with
  none, 0.84 to 0.93 with all. Most of the gain was in place at 50%.
- **Sharp active marks (4) and the one repressive experiment.** The curve rose weakly up to "all".
  The differences from 75% are inside the SE for the sharp active marks.

The experiments in which fewer assays were better are not the experiments where the model trails
the best rival on the board (rank correlation between the gap in board rank and the gain from the
core marks only: -0.34, 21 experiments, computed from `thin_by_target.tsv` and
`../../room_diag/availability_noceil_w0.625.tsv`). So step 1 does not show that the mismatch causes
the rank gap in rich cell types.

### 3b. The best visible set for each mark group

This is the same step 1 result, stated as a choice that could be made at prediction time
(`best_set.py`, `best_set.tsv`). H2A.Z is apart from the rare acetylation marks here, because the
two behave in opposite ways. "Gain" is the best set minus "all visible", paired by experiment, with
the SE over experiments. The 25%, 50% and 75% levels are means over 4 random subsets.

| mark group | experiments | best set by correlation at 800 bp | gain in correlation (SE) | experiments better than "all" | best set by likelihood loss | change in loss (SE) |
|---|---|---|---|---|---|---|
| broad active | 5 | core marks only | +0.029 (0.009) | 5 of 5 | core marks only | -0.007 (0.020), a tie |
| H2A.Z | 2 | none (control and cross-cell mean only) | +0.061 (0.023) | 2 of 2 | none | -0.033 (0.021) |
| rare acetylation marks | 9 | all | 0 (75%: -0.001, SE 0.002) | | all | 0 |
| sharp active | 4 | all | 0 (core marks only: -0.008, SE 0.015) | | all | 0 |
| repressive | 1 | all | 0 (75%: -0.016) | | all | 0 |

What the PI can act on:

1. **Broad active marks in rich cell types: show the model the core marks only.** The gain held
   for 5 of 5 experiments (H4K20me1, H3K79me2, H3K79me1, H3K4me1, H3K36me3). For the likelihood the
   choice is a tie, so the gain is in the order of the bins, not in the calibration.
2. **H2A.Z in rich cell types: show no same-cell assay.** Two experiments only, both in the same
   direction, with a large effect (+0.083 and +0.038).
3. **All other groups: keep all assays visible.**

Three limits apply before this is used. First, this table reads validation experiments, so it
shows that a gain exists; it cannot be the selection rule. The rule (which set for which assay)
must be chosen by the same thinning check on training experiments, each hidden in turn. Second,
the numbers are count-level measures on sampled windows of seed 0, not board scores. Third, the
ridge regression in the blend reads all same-cell assays itself, so the gain inside the blend may
be smaller than the gain for the model alone.

## 4. Proposal

1. No change to the recipe now. Step 1 measures the model's count prediction, not the board.
2. The model, in rich cell types, does not turn more visible assays into more accuracy beyond half
   of them, and for broad active marks and H2A.Z the extra assays cost accuracy. This is consistent
   with the finding that the neighbour-cell ridge regression gains from its per-target fit on
   same-cell assays: the model under-uses the same inputs in the many-visible regime.
3. If step 2 improves the rich cell types without a loss in cell types with 4 or fewer assays, the
   proposal will be to train the three seeds with the leave-one mask and score them on the board.
4. A stop-gap that needs no training exists as an option, and it is not proposed yet: predict broad
   active targets in rich cell types from the core marks only. It needs a board score first, and
   the choice of the visible set must be made on training experiments, never on validation ones.

## 5. Next steps, ranked

1. Collect step 2 (`bash step2_collect.sh`; no cluster cost beyond the reserved jobs). Read the
   rich cell types first, then the cell types with 4 or fewer assays.
2. Score the step 2 model on the rendered pilot board with the frozen scorer, beside the unchanged
   seed 0 (whose predictions exist): new predictions of 43 targets on three chromosomes, about 44
   CPU-h used and about 55 CPU-h reserved, plus about 10 CPU-h for rendering and scoring both. This
   did not fit the cap of this lead.
3. Repeat the thinning check on training experiments held out by the mask (no validation data), to
   choose a visible set per mark group fairly. About 10 CPU-h.
4. If step 2 shows a direction: seeds 1 and 2 with the same mask, about 130 CPU-h used.

## 6. Not determined

1. Any board score. All numbers here are count-level measures on 900 sampled windows of the pilot
   chromosomes.
2. The effect of the changed mask (step 2 is running).
3. The seed-to-seed spread of the step 1 curve. Seeds 1 and 2 were not run, to hold the cap.
4. The sampling noise over windows for each experiment. The per-window sums are on Fir
   (`thin_s0/*.npz`); only the noise over random subsets and over experiments is reported.
5. Whether rare assays or rich cell types drive the rank gap. Step 1 does not separate them.
6. The repressive group in rich cell types: it has one experiment.

## Files

| file | content |
|---|---|
| `thin.py`, `thin_job.sh` | the thinning check (one array task per experiment) |
| `thin_s0/*.tsv`, `thin_rows.tsv` | raw rows, one per experiment and visible set |
| `thin_by_target.tsv`, `thin_curve.tsv`, `thin_analyze.py` | the step 1 tables and their script |
| `targets_rich.tsv` | the 21 validation experiments in rich cell types |
| `mixture_choice.py`, `mixture_choice.tsv` | the choice of the mask mixture, training table only |
| `config_leave_one.json` | the step 2 training config |
| `step2_collect.sh`, `step2_analyze.py` | fetch and tabulate step 2 |
| `JOBS.tsv`, `DECISIONS.md` | every job, every choice |
| `tools/minicandi/dataset.py`, `tests/test_minicandi_mask_leave_one.py` | the mask scheme and its test |
