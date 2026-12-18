# Strength-randomised real targets: result for the first arm (second arm pending)

Date: 2026-12-18. One seed for each model. One seed gives a direction; it does not give a measured gain.

Terms used here. A library is one sequencing experiment (one assay in one cell type). The enrichment strength of a library is the contrast between its signal regions and its background. A fitted library is a training library that the model trained on. A left-out library is one of the 47 training libraries that the fold removed from training (190 fitted, 47 left out of 237). The gap is the mean of a measure over left-out libraries minus its mean over fitted libraries. The strength draw is the new training key `target_strength_draw`: for each training window, the hidden target library is made weaker or stronger by a random amount of at most 1 log2 unit. "Squared error over variance" is the mean squared error of the predicted mean divided by the variance of the observed signal. "PIT deviation" is the mean absolute distance between the probability integral transform of the observations and the uniform distribution (0 is perfect calibration). SE is the standard error.

## 1. Answer

The strength draw alone does not pass the rule that was written before the result. It reduced the gap in squared error over variance to 0.60 of the baseline gap (5% to 95% bootstrap interval 0.37 to 0.80), which is between the two thresholds (0.5 works, 0.8 fails), and it did not reduce the gap in PIT deviation (ratio 1.21, interval 0.77 to 1.83), which is on the failing side. The model with the draw is not worse on any group of libraries and is better calibrated on validation libraries (PIT deviation 0.0255 against 0.0343, difference -0.0088 with SE 0.0026), so the draw is a small gain in calibration but it does not remove the difference between fitted and left-out libraries.

The second arm (the strength draw together with identity covariates removed on the output side) is still training. Its row is marked pending below.

## 2. Comparison table

Regions: 64 regions of the pilot chromosomes, 1,024 windows for each library, imputation condition (the target is hidden). Libraries: 48 fitted and 47 left-out. The gap is weighted by mark group with the composition of the 47 left-out libraries. The SE of each gap and the interval of each ratio come from 4,000 bootstrap resamples of libraries. Source: `tables/gap_ratio.tsv`, `tables/gap.tsv`.

| model | gap, squared error over variance (SE) | ratio to baseline (5% to 95%) | gap, PIT deviation (SE) | ratio to baseline (5% to 95%) |
|---|---|---|---|---|
| fold baseline | 0.203 (0.058) | 1 | 0.0127 (0.0036) | 1 |
| strength draw alone | 0.122 (0.044) | 0.60 (0.37 to 0.80) | 0.0153 (0.0045) | 1.21 (0.77 to 1.83) |
| strength draw with anonymous targets | pending | pending | pending | pending |
| anonymous targets alone (sibling lead, interim) | 0.108 (0.054) | 0.52, no interval | 0.0150 (0.0061) | 1.22, no interval |

The row "anonymous targets alone" comes from the sibling lead's table (`cruxvault/results/t434/leads/synthetic-libraries/tables/gap.tsv` on branch `exp/t434-lead-synthetic-libraries`). That table uses 42 fitted libraries and its own baseline gap (0.207 and 0.0123). Its ratios are a division of two gaps without a paired bootstrap.

Decision rule, as written before the result: the arm works if both gap ratios are at most 0.5 and left-out libraries are not worse; the arm fails if the gap stays at 0.8 of the baseline or more.

- Squared error over variance: ratio 0.60. The share of bootstrap resamples with a ratio at most 0.5 is 0.22. The share with a ratio at least 0.8 is 0.05. Reading: between the thresholds.
- PIT deviation: ratio 1.21. The share of resamples with a ratio at least 0.8 is 0.94. Reading: fails.
- Verdict: the arm does not pass. No pilot board was run, as ordered.

The mean levels behind the gaps (`tables/gap.tsv`, unweighted means):

| model | measure | fitted (48) | left-out (47) |
|---|---|---|---|
| fold baseline | squared error over variance | 0.597 | 0.801 |
| strength draw alone | squared error over variance | 0.594 | 0.717 |
| fold baseline | PIT deviation | 0.0144 | 0.0271 |
| strength draw alone | PIT deviation | 0.0136 | 0.0289 |

Paired differences on the same libraries, arm minus baseline (`tables/paired.tsv`; SE is the SE of the paired difference):

| libraries | squared error over variance | PIT deviation | CRPS | scale error part of CRPS | Pearson correlation |
|---|---|---|---|---|---|
| fitted (48) | -0.003 (0.008) | -0.0009 (0.0017) | +0.004 (0.003) | -0.0021 (0.0008) | +0.001 (0.003) |
| left-out (47) | -0.083 (0.035) | +0.0018 (0.0034) | -0.021 (0.021) | -0.0058 (0.0023) | -0.002 (0.004) |
| validation (41) | -0.046 (0.030) | -0.0088 (0.0026) | -0.014 (0.006) | -0.0079 (0.0026) | +0.002 (0.004) |

CRPS is the continuous ranked probability score. Its scale error part is the share of CRPS that a single multiplier on the predicted distribution would remove.

The gain in squared error on left-out libraries is concentrated. Two libraries carry most of it (an H3K79me1 library, 2.11 to 0.85, and a DNase-seq library, 1.56 to 0.60). Without the three largest improvements the mean paired change is -0.031, and 57% of left-out libraries improved. The gap between medians did not change (0.172 baseline, 0.173 with the draw). The gap between 10%-trimmed means changed from 0.151 to 0.108. These numbers were computed from `tables/per_library.tsv`. The baseline gap is therefore partly a small number of badly scaled libraries, and the draw repairs those.

Calibration on validation libraries, scored assays only (9 assays, 25 libraries, mean over assays; `tables/validation.tsv`):

| measure | fold baseline | strength draw alone |
|---|---|---|
| coverage of the 90% interval, raw | 0.959 | 0.962 |
| coverage of the 90% interval, value for perfect calibration of a discrete count | 0.970 | 0.970 |
| coverage of the 90% interval in the peak band, raw (calibrated value 0.919) | 0.850 | 0.816 |
| pooled PIT deviation | 0.0248 | 0.0197 |
| worst-stratum PIT deviation | 0.0714 | 0.0668 |
| CRPS | 0.688 | 0.677 |
| CRPS, oracle-scaled part | 0.679 | 0.672 |
| CRPS, scale error part | 0.0098 | 0.0053 |
| negative log likelihood | 1.300 | 1.290 |
| squared error over variance | 0.699 | 0.706 |
| Pearson correlation | 0.595 | 0.600 |
| observed over predicted, peak band (predicted mean 12.8 to 25.6) | 0.870 | 0.892 |
| observed over predicted, background band (predicted mean under 0.05), mean over libraries | 28.2 | 23.0 |

The table has no SE for each row; the paired table above gives the SE over all 41 validation libraries. The background ratio as a mean over libraries is dominated by a few libraries (SD over libraries is about 100). The pooled background ratio over all bins of the 41 validation libraries is 2.07 for the baseline and 0.75 for the draw (`tables/gap.tsv`, rows "pooled bins"). The coverage in the peak band went down (0.850 to 0.816), which is a cost of the draw.

Second route for the headline. (1) The baseline gap was checked against the calibration lead's table (`cruxvault/results/t434/leads/calibration/tables/fold_fitted_vs_left_out.tsv` on branch `exp/t434-lead-calibration`), which was computed by another script on another sample of fitted libraries (42). That table gives squared error over variance 0.8006 on left-out and 0.5848 on fitted libraries, a gap of 0.216, and PIT deviation 0.0271 and 0.0147, a gap of 0.0124. This lead measured 0.8006 and 0.5967 (gap 0.204), and 0.0271 and 0.0144 (gap 0.0127). The left-out means agree to four digits, and the gaps agree within 0.2 SE. (2) The ratio was recomputed without group weights: 0.605 for squared error over variance and 1.206 for PIT deviation (`tables/gap_ratio.tsv`).

Realism guard. Under the draw that training used, 0.65 of drawn libraries had a signal-to-background contrast inside the 10th to 90th percentile range of real libraries of the same mark group, against 0.71 for untransformed libraries (ratio 0.91; `tables/guard_ranges.tsv`). The transform is weaker than requested on repressive marks: a requested +1 log2 gave +0.58 (`tables/guard_shift.tsv`).

## 3. Breakdown by mark group

Gap for each mark group (left-out mean minus fitted mean, from `tables/per_library.tsv`; group sizes are small, so each row is a direction only):

| mark group | left-out, fitted libraries | gap in squared error over variance, baseline | with the draw | gap in PIT deviation, baseline | with the draw |
|---|---|---|---|---|---|
| sharp active | 27, 28 | 0.163 | 0.114 | 0.0115 | 0.0141 |
| broad active | 10, 10 | 0.271 | 0.120 | 0.0101 | 0.0168 |
| repressive | 7, 7 | 0.204 | 0.199 | 0.0031 | 0.0108 |
| accessibility | 3, 3 | 0.336 | 0.027 | 0.0543 | 0.0323 |

Paired change on validation libraries, arm minus baseline (`tables/paired.tsv`):

| mark group | libraries | squared error over variance (SE) | PIT deviation (SE) |
|---|---|---|---|
| sharp active | 21 | -0.001 (0.024) | -0.0101 (0.0039) |
| broad active | 13 | -0.145 (0.081) | -0.0122 (0.0042) |
| repressive | 6 | 0.000 (0.008) | +0.0055 (0.0036) |
| accessibility | 1 | +0.002 | -0.0240 |

Repressive marks got nothing from the draw in either table. This agrees with the guard: the transform moves the contrast of repressive libraries the least.

## 4. Proposal

Do not add the strength draw alone to the recipe on this evidence. It fails the written rule, and one seed cannot resolve a board difference (the seed spread of the model on the pilot board is 0.032). Keep the key in the code (off by default, bit-exact, tested) because it is the cheap arm of two possible combinations: with anonymous targets (the second arm, in flight), and as a calibration aid (PIT deviation on validation libraries fell by 0.0088 with SE 0.0026).

The result says something about the cause. The model with the draw still cannot predict the strength of a library that it never fitted: the SD of the best single strength correction over left-out libraries is 0.55 log2 for the baseline and 0.62 log2 with the draw (`tables/per_library.tsv`). The draw made the model less confident about the strength of fitted libraries (mean absolute correction on fitted libraries 0.05 to 0.10 in natural-log units), and it removed some large errors. It did not give the model information about the strength of an unseen library, because that information is not in the inputs.

## 5. Next steps, ranked, with cost

1. Finish the second arm (no new cost beyond jobs already reserved). Then rerun `python summarize.py gap <raw> tables` and fill the pending row.
2. If the second arm also stays above 0.5: stop this line for the recipe. The remaining route is an input that carries the strength of the target library (for example a statistic of the library that is known at prediction time), which the PI stopped once before for cost reasons; that is a direction decision for the PI.
3. If the second arm passes: two more seeds of that arm and of the baseline on the same fold (about 40 CPU-h for each training run at the measured rate), then the pilot board.
4. Optional, low cost (about 2 CPU-h): a draw with a mark-group-specific transform for repressive marks, because the present transform reaches only 58% of the requested change there.

## 6. Not determined

- The second arm. It is pending.
- Whether the 0.60 ratio in squared error over variance is real. The interval (0.37 to 0.80) covers both thresholds, and two libraries carry most of the change. This needs seeds.
- The effect on the pilot board and on the validation board. No board was run, by order.
- Whether the lower coverage in the peak band (0.850 to 0.816) is a seed effect.
- An unrelated test fails on this branch and on the branch point: `tests/test_minicandi_recipe_keys.py::test_defaults_are_bit_identical_to_the_tree_before`. It fails in the same way with this lead's dataset change reverted. It was not fixed here.

## Compute

Reserved 186.25 CPU-h of the 200 CPU-h cap (`JOBS.tsv`; 194.25 if the job that was cancelled while pending is counted). The first arm trained 20,000 steps in 3 h 50 min on 12 CPUs.

**TL;DR:** The strength draw alone does not pass the written rule: the gap in squared error over variance fell to 0.60 of the baseline gap (interval 0.37 to 0.80; the baseline gap 0.203 was confirmed by the calibration lead's table), and the gap in PIT deviation did not fall (ratio 1.21). The model is not worse anywhere and is better calibrated on validation libraries, but it still cannot predict the strength of a library that it never fitted. The next step is the second arm, which is in flight; no board run is justified now.
