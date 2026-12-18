# Lead: the training mask against the scored task

Status on 2026-12-18: complete. Step 1 (no training) ran on validation and on training experiments.
Step 2 (one seed with a changed mask) trained in two jobs and is scored on the paired window
sample. It showed no gain, so the rendered pilot board was not run.

Terms. A **rich cell type** is a cell type with more than 12 training assays. The **board task** is
the prediction of one hidden assay of a cell type with every other assay visible. **Thinning** is
the removal of whole assays from the model's input at prediction time. The **core marks** are
H3K4me3, H3K4me1, H3K27ac, H3K27me3, H3K9me3, H3K36me3 and DNase-seq.

## 1. The answer

The mismatch is real as a description, and it is not the cause of the weakness: the fix did not
help. In rich cell types the model's accuracy stops rising once half of the other assays are
visible (21 validation and 50 training experiments, seed 0). One seed trained with the board task
in a quarter of its windows did not improve the rich cell types: the correlation at 800 bp changed
by -0.007 (SE 0.006) over 21 experiments and the likelihood loss by +0.013 (SE 0.014), which is a
tie, and the cell types with 4 or fewer assays were also a tie.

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

The run. `runs/base_mm_nd_leave_one/seed0` under the lead's scratch folder on Fir. The mask
(`mask_scheme: leave_one`, `mask_loo_prob: 0.25`, off by default) hides exactly one assay and shows
all the others in a quarter of the training windows, and uses the current mask in the other
windows. The choice of a quarter was made on the training table only (`mixture_choice.tsv`): it
raises the share of board-task windows in rich cell types from 0.4% to 25%, and it lowers the
hidden assays per window by 16% (2.78 to 2.34). Everything else equals the base configuration
(993,615 parameters, 160,000 windows, 20,000 steps, seed 0; `run_leave_one_s0.json`).

The run took two jobs. The first job (11484584) ran at about a third of the expected speed on its
node and reached its limit of 6 h 15 min at step 11,233. The resume job (11503666, 16 CPUs, 64 GB)
continued from the checkpoint ("resume: step 11233, windows 89864 of 160000") and finished in 3 h
1 min. The resume restores the optimizer, the step and the random states, and the learning rate is
a function of the step, so the schedule is the one of an unbroken run; the last logged learning
rate (0.0001) equals the base run's.

Scoring (`step2_collect.sh`, `step2_analyze.py`, `step2_by_target.tsv`, `step2_summary.tsv`). Both
models predicted all 43 validation experiments with every other assay visible, on the same 900
windows of chr1, chr8 and chr21 as step 1. The baseline is the unchanged seed 0 through the same
script; a repeat of one baseline row with the lead's code copy matched to the last digit. The
difference is the new model minus the unchanged model, paired by experiment; the SE is over
experiments. This is one seed and a count-level measure, not a board score. The parent agent
reports a seed spread of 0.032 for the unchanged model on the pilot board, so only the paired
differences are read here.

| cell types by training assays | experiments | correlation at 800 bp, unchanged | new mask | difference (SE) | experiments better | likelihood loss, unchanged | new mask | difference (SE) | experiments better |
|---|---|---|---|---|---|---|---|---|---|
| more than 12 | 21 | 0.833 | 0.826 | -0.007 (0.006) | 10 of 21 | 1.528 | 1.541 | +0.013 (0.014) | 8 of 21 |
| 9 to 12 | 5 | 0.648 | 0.653 | +0.005 (0.012) | 3 of 5 | 2.499 | 2.286 | -0.213 (0.145) | 4 of 5 |
| 5 to 8 | 11 | 0.786 | 0.779 | -0.007 (0.009) | 5 of 11 | 1.792 | 1.790 | -0.001 (0.007) | 6 of 11 |
| 4 or fewer | 6 | 0.782 | 0.793 | +0.011 (0.015) | 4 of 6 | 1.849 | 1.867 | +0.017 (0.017) | 2 of 6 |
| all | 43 | 0.792 | 0.789 | -0.003 (0.004) | 22 of 43 | 1.753 | 1.737 | -0.016 (0.020) | 20 of 43 |

Reading.

1. **Rich cell types: no gain.** Every difference is inside its SE, and the sign is against the new
   mask on both measures. Second route: the median difference is -0.002 in correlation and +0.003
   in loss, and 10 of 21 experiments improved. The gate for the rendered pilot board (a gain in rich
   cell types larger than its SE) is not met, so the board was not run.
2. **Cell types with 4 or fewer assays: no harm shown.** The correlation rose by 0.011 (SE 0.015)
   and the loss rose by 0.017 (SE 0.017). Both are ties.
3. **Within the rich cell types by mark group** (`step2_summary.tsv`): broad active -0.003 (SE
   0.011, 5 experiments), sharp active -0.010 (0.009, 4), other acetylation marks and H2A.Z 0.000
   (0.005, 11), repressive -0.082 (1 experiment, H3K9me3). The two H2A.Z experiments rose by 0.016
   and 0.028, and both stay below their level with no assay visible in step 1 (0.904 and 0.862).
4. The held-out training loss in the two logs (1.069 for the new mask, 1.251 for the unchanged
   model) is not a comparison: each run measures it under its own mask.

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

What the table suggested (section 3c then tested it on training experiments, and it failed):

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

### 3c. The rule from training experiments, applied to the validation experiments

Method (`thin.py --from-train`, Fir jobs 11503683 and 11504061; `train_rule.py`). The same check ran
on 50 training experiments in the 6 rich cell types (`targets_train_rich.tsv`): all 20 broad
active, all 3 H2A.Z, all 11 repressive, 8 sharp active and 8 rare acetylation experiments, 300
windows each, seed 0. The target was not an input. The rule was fixed before the result
(`DECISIONS.md`, entry 17): per mark group, take the best of "all", "core marks only" and "none" by
the mean correlation at 800 bp, and adopt it only if its gain over "all" is larger than 2 SE.

Training experiments (`train_curve.tsv`; difference from "all visible", SE over targets):

| mark group | training targets | all visible | none | core marks only | 50% | 75% | rule |
|---|---|---|---|---|---|---|---|
| broad active | 20 | 0.803 | -0.052 (0.019) | -0.003 (0.010) | +0.003 (0.003) | +0.002 (0.001) | all |
| H2A.Z | 3 | 0.780 | -0.016 (0.001) | +0.001 (0.004) | +0.002 (0.002) | +0.003 (0.001) | all |
| repressive | 11 | 0.714 | +0.010 (0.011) | +0.011 (0.009) | +0.002 (0.006) | +0.002 (0.002) | all |
| sharp active | 8 | 0.831 | -0.037 (0.015) | -0.009 (0.008) | -0.001 (0.003) | +0.003 (0.001) | all |
| rare acetylation marks | 8 | 0.903 | -0.098 (0.019) | -0.037 (0.006) | -0.004 (0.004) | -0.002 (0.001) | all |

The rule is "all assays visible" for every mark group. Applied to the 21 validation experiments it
changes nothing, so its count-level gain is 0 (`rule_on_validation.tsv`):

| mark group | validation experiments | rule from training experiments | gain | hindsight choice on validation | hindsight gain (SE) |
|---|---|---|---|---|---|
| broad active | 5 | all | 0 | core marks only | +0.029 (0.009) |
| H2A.Z | 2 | all | 0 | none | +0.061 (0.023) |
| repressive | 1 | all | 0 | all | 0 |
| sharp active | 4 | all | 0 | all | 0 |
| rare acetylation marks | 9 | all | 0 | all | 0 |

Reading.

1. **The gain from fewer visible assays did not reproduce on training experiments.** For broad
   active marks the core marks only gave -0.003 (SE 0.010) over 20 training targets, against +0.029
   on the 5 validation experiments. For H2A.Z, no assay visible gave -0.016 on 3 training targets,
   against +0.061 on the 2 validation experiments. A rule chosen fairly does not exist, so the
   hindsight gain of section 3b cannot be used at prediction time. No pilot board is proposed
   for it.
2. **The plateau did reproduce.** On the training experiments too, half of the assays gave the same
   correlation as all of them in every mark group (differences of -0.004 to +0.003, each inside 2
   SE). This part of step 1 is solid: beyond half of the visible assays the model gains nothing.
3. **Two explanations of the difference between training and validation experiments remain open.**
   Either the 7 validation experiments are a small sample (5 and 2) and the hindsight gain is in
   part selection, or the model behaves differently on an experiment it never trained on: on
   training targets it has learned to use the full set, and on a held-out target the extra assays
   mislead it. The second explanation is the mismatch itself, and step 2 tests it. This check
   cannot separate the two, because every training target here was seen in training.

## 4. Proposal

1. **No change to the recipe and no change to the training mask.** A mask that trains the board
   task in a quarter of the windows gave no gain where the mismatch predicted one. Do not train
   seeds 1 and 2 with it. The flag stays in the code, off by default.
2. **Drop "show fewer assays at prediction time".** The rule chosen on training experiments is "all
   assays visible" for every mark group (section 3c).
3. **What stands, for the model:** in rich cell types the model draws nothing from the second half
   of the visible assays (validation and training experiments), while the ridge regression gains
   from a per-target fit on the same assays. Showing the model the board task more often does not
   change this. So the limit is more likely in how the model combines many same-cell assays for a
   given target (capacity or architecture of the assay mixing) than in how often it sees the task.
   This points at the leads on model size and on a per-target or attention-style combination of
   same-cell assays, not at masking.

## 5. Next steps, ranked

1. Close this lead. Cost: none.
2. Optional, no training, about 6 CPU-h reserved: repeat the thinning curve of step 1 on the new
   checkpoint for the 21 rich-cell experiments. It would show whether the new mask moved the
   plateau at all (the model now uses the second half of the assays, without a net gain) or left it
   in place. It informs the architecture leads; it cannot change the proposal above.
3. Not recommended: the rendered pilot board for the new checkpoint (about 75 CPU-h reserved). Its
   gate is not met, and one seed against a seed spread of 0.032 could not show a difference of the
   size seen here.
4. Not recommended: a stronger mixture (half of the windows). The direction at a quarter is flat to
   negative in rich cell types, so more of the same has no support.

## 6. Not determined

1. Any board score. All numbers are count-level measures on sampled windows of the pilot
   chromosomes (900 windows for validation experiments, 300 for training experiments).
2. The seed-to-seed spread of every table here. Step 1 and step 2 are seed 0 only. A true effect of
   the new mask smaller than about 0.01 in correlation cannot be excluded.
3. The sampling noise over windows for each experiment (the per-window sums are on Fir, `*.npz`).
4. Why the first training job ran at a third of the speed (contention on its node is likely; the
   resume job on another node ran at the base speed).
5. Why fewer visible assays helped on 7 validation experiments and not on 23 training experiments
   of the same mark groups (small sample, or a difference between seen and unseen targets).
6. Whether another mixture probability, or a mask on "one or two hidden", would behave differently.
7. Whether rare assays or rich cell types drive the rank gap to the best rival.

## Files

| file | content |
|---|---|
| `thin.py`, `thin_job.sh` | the thinning check (one array task per experiment) |
| `thin_s0/*.tsv`, `thin_rows.tsv` | raw rows, one per experiment and visible set |
| `thin_by_target.tsv`, `thin_curve.tsv`, `thin_analyze.py` | the step 1 tables and their script |
| `targets_rich.tsv` | the 21 validation experiments in rich cell types |
| `mixture_choice.py`, `mixture_choice.tsv` | the choice of the mask mixture, training table only |
| `config_leave_one.json` | the step 2 training config |
| `step2_collect.sh`, `step2_analyze.py`, `step2_by_target.tsv`, `step2_summary.tsv`, `wscore_base/`, `wscore_arm/`, `run_leave_one_s0.json` | step 2: scripts, rows, tables and the run record |
| `thin_train_s0/`, `targets_train_rich.tsv`, `train_rule.py`, `train_curve.tsv`, `train_rule.tsv`, `rule_on_validation.tsv` | the check on training experiments and the rule |
| `best_set.py`, `best_set.tsv` | the best visible set per mark group (validation, hindsight) |
| `JOBS.tsv`, `DECISIONS.md` | every job, every choice |
| `tools/minicandi/dataset.py`, `tests/test_minicandi_mask_leave_one.py` | the mask scheme and its test |
