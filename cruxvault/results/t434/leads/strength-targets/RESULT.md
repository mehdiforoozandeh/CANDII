# Strength-randomised real targets: result for both arms

Date: 2026-12-18. One seed for each model. One seed gives a direction; it does not give a measured gain.

Terms used here. A library is one sequencing experiment (one assay in one cell type). The enrichment strength of a library is the contrast between its signal regions and its background. A fitted library is a training library that the model trained on. A left-out library is one of the 47 training libraries that the fold removed from training (190 fitted, 47 left out of 237). The gap is the mean of a measure over left-out libraries minus its mean over fitted libraries. The strength draw is the new training key `target_strength_draw`: for each training window, the hidden target library is made weaker or stronger by a random amount of at most 1 log2 unit. Anonymous targets is the sibling lead's key `covariate_drop_fields_output`: the six identity covariates of the target library (pipeline, pipeline version, lab, platform, antibody, donor) are neutral on the output side. "Squared error over variance" is the mean squared error of the predicted mean divided by the variance of the observed signal. "PIT deviation" is the mean absolute distance between the probability integral transform of the observations and the uniform distribution (0 is perfect calibration). CRPS is the continuous ranked probability score. SE is the standard error.

The two arms: (a) "draw alone", the strength draw; (b) "draw with anonymous targets", the strength draw together with anonymous targets.

## 1. Answer

Neither arm passes the rule that was written before the result. The draw alone left the gap at 0.60 of the baseline gap in squared error over variance and at 1.21 in PIT deviation. The draw with anonymous targets brought the gap to 0.10 and 0.34 of the baseline gap, but it did so by making fitted libraries worse (squared error over variance 0.597 to 0.707, PIT deviation 0.0144 to 0.0371), and it made calibration worse on left-out libraries (PIT deviation +0.0143, SE 0.0058) and on validation libraries (+0.0109, SE 0.0045), so the condition "left-out libraries not worse" fails.

## 2. Comparison table

Regions: 64 regions of the pilot chromosomes, 1,024 windows for each library, imputation condition (the target is hidden). Libraries: 48 fitted, 47 left-out, 41 validation. The gap is weighted by mark group with the composition of the 47 left-out libraries. The SE of each gap and the interval of each ratio come from 4,000 bootstrap resamples of libraries. Source: `tables/gap_ratio.tsv`, `tables/gap.tsv`.

| model | gap, squared error over variance (SE) | ratio to baseline (5% to 95%) | gap, PIT deviation (SE) | ratio to baseline (5% to 95%) |
|---|---|---|---|---|
| fold baseline | 0.203 (0.058) | 1 | 0.0127 (0.0036) | 1 |
| draw alone | 0.122 (0.044) | 0.60 (0.37 to 0.80) | 0.0153 (0.0045) | 1.21 (0.77 to 1.83) |
| draw with anonymous targets | 0.020 (0.069) | 0.10 (-0.65 to 0.51) | 0.0044 (0.0070) | 0.34 (-0.65 to 1.26) |
| anonymous targets alone (sibling lead, interim) | 0.108 (0.054) | 0.52, no interval | 0.0150 (0.0061) | 1.22, no interval |

The row "anonymous targets alone" comes from the sibling lead's table (`cruxvault/results/t434/leads/synthetic-libraries/tables/gap.tsv` on branch `exp/t434-lead-synthetic-libraries`). That table uses 42 fitted libraries and its own baseline gap (0.207 and 0.0123). Its ratios are a division of two gaps without a paired bootstrap.

Decision rule, as written before the result: the arm works if both gap ratios are at most 0.5 and left-out libraries are not worse; the arm fails if the gap stays at 0.8 of the baseline or more.

- Draw alone. Squared error over variance: ratio 0.60; 0.22 of resamples at most 0.5; 0.05 at least 0.8. PIT deviation: ratio 1.21; 0.94 of resamples at least 0.8. Reading: between the thresholds on the first measure, fails on the second. Does not pass.
- Draw with anonymous targets. Squared error over variance: ratio 0.10; 0.94 of resamples at most 0.5. PIT deviation: ratio 0.34; 0.64 of resamples at most 0.5; 0.19 at least 0.8. Both point ratios meet the 0.5 threshold. The condition on left-out libraries fails (PIT deviation worse by 2.5 SE, see the paired table). Does not pass.
- No pilot board was run, because no arm passed.

The mean levels behind the gaps (`tables/gap.tsv`, unweighted means over libraries):

| model | squared error over variance, fitted | left-out | PIT deviation, fitted | left-out |
|---|---|---|---|---|
| fold baseline | 0.597 | 0.801 | 0.0144 | 0.0271 |
| draw alone | 0.594 | 0.717 | 0.0136 | 0.0289 |
| draw with anonymous targets | 0.707 | 0.728 | 0.0371 | 0.0415 |

The second arm closed the gap from the wrong side: the level on left-out libraries is the same as for the draw alone (0.728 against 0.717), and the level on fitted libraries rose to meet it.

Paired differences on the same libraries, arm minus baseline (`tables/paired.tsv`; the number in parentheses is the SE of the paired difference):

| libraries | arm | squared error over variance | PIT deviation | CRPS | scale error part of CRPS | Pearson correlation |
|---|---|---|---|---|---|---|
| fitted (48) | draw alone | -0.003 (0.008) | -0.0009 (0.0017) | +0.004 (0.003) | -0.0021 (0.0008) | +0.001 (0.003) |
| fitted (48) | draw with anonymous targets | +0.110 (0.054) | +0.0227 (0.0043) | +0.049 (0.011) | +0.0071 (0.0036) | -0.018 (0.007) |
| left-out (47) | draw alone | -0.083 (0.035) | +0.0018 (0.0034) | -0.021 (0.021) | -0.0058 (0.0023) | -0.002 (0.004) |
| left-out (47) | draw with anonymous targets | -0.073 (0.034) | +0.0143 (0.0058) | +0.011 (0.013) | +0.0069 (0.0053) | -0.009 (0.006) |
| validation (41) | draw alone | -0.046 (0.030) | -0.0088 (0.0026) | -0.014 (0.006) | -0.0079 (0.0026) | +0.002 (0.004) |
| validation (41) | draw with anonymous targets | -0.041 (0.044) | +0.0109 (0.0045) | +0.008 (0.012) | +0.0059 (0.0065) | -0.007 (0.006) |

The scale error part of CRPS is the share of CRPS that a single multiplier on the predicted distribution would remove.

Direct comparison of the two arms on validation libraries (second arm minus first arm, computed from `tables/per_library.tsv`): PIT deviation +0.0197 (SE 0.0043), CRPS +0.022 (SE 0.012), squared error over variance +0.005 (SE 0.021). Adding anonymous targets to the draw gave no accuracy and cost calibration.

The gain of the draw alone in squared error on left-out libraries is concentrated. Two libraries carry most of it (an H3K79me1 library, 2.11 to 0.85, and a DNase-seq library, 1.56 to 0.60). The gap between medians did not change (0.172 baseline, 0.173 with the draw alone). The gap between 10%-trimmed means changed from 0.151 to 0.108 (0.057 for the second arm).

Calibration on validation libraries, scored assays only (9 assays, 25 libraries, mean over assays; `tables/validation.tsv`):

| measure | fold baseline | draw alone | draw with anonymous targets |
|---|---|---|---|
| coverage of the 90% interval, raw | 0.959 | 0.962 | 0.964 |
| coverage of the 90% interval, value for perfect calibration of a discrete count | 0.970 | 0.970 | 0.969 |
| coverage of the 90% interval in the peak band, raw (calibrated value 0.919) | 0.850 | 0.816 | 0.867 |
| pooled PIT deviation | 0.0248 | 0.0197 | 0.0502 |
| worst-stratum PIT deviation | 0.0714 | 0.0668 | 0.0812 |
| CRPS | 0.688 | 0.677 | 0.708 |
| CRPS, oracle-scaled part | 0.679 | 0.672 | 0.677 |
| CRPS, scale error part | 0.0098 | 0.0053 | 0.0304 |
| negative log likelihood | 1.300 | 1.290 | 1.325 |
| squared error over variance | 0.699 | 0.706 | 0.722 |
| Pearson correlation | 0.595 | 0.600 | 0.597 |
| observed over predicted, peak band (predicted mean 12.8 to 25.6) | 0.870 | 0.892 | 0.934 |
| observed over predicted, background band (predicted mean under 0.05), mean over libraries | 28.2 | 23.0 | 26.5 |

This table has no SE for each row; the paired table above gives the SE over all 41 validation libraries. The background ratio as a mean over libraries is dominated by a few libraries. The pooled background ratio over all bins of the 41 validation libraries is 2.07 for the baseline, 0.75 for the draw alone and 1.95 for the second arm (`tables/gap.tsv`, rows "pooled bins").

Peak-band coverage cost. The draw alone lowered the raw 90% coverage in the peak band: 0.850 to 0.816 on the scored assays. As a paired difference over the libraries that have bins in the peak band, the change is -0.018 (SE 0.011, 25 validation libraries) and -0.023 (SE 0.014, 23 left-out libraries). That is 1.6 SE, a direction and not a measured cost. The second arm did not have this cost (+0.034, SE 0.022, on validation libraries).

Second route for the headline. (1) The baseline gap was checked against the calibration lead's table (`cruxvault/results/t434/leads/calibration/tables/fold_fitted_vs_left_out.tsv` on branch `exp/t434-lead-calibration`), which was computed by another script on another sample of fitted libraries (42). That table gives squared error over variance 0.8006 on left-out and 0.5848 on fitted libraries, a gap of 0.216, and PIT deviation 0.0271 and 0.0147, a gap of 0.0124. This lead measured 0.8006 and 0.5967 (gap 0.204), and 0.0271 and 0.0144 (gap 0.0127). (2) The ratios were recomputed without group weights: 0.605 and 1.206 for the draw alone, 0.102 and 0.343 for the second arm (`tables/gap_ratio.tsv`). (3) The medians and trimmed means above give the same order of the three models.

Realism guard. Under the draw that training used, 0.65 of drawn libraries had a signal-to-background contrast inside the 10th to 90th percentile range of real libraries of the same mark group, against 0.71 for untransformed libraries (ratio 0.91; `tables/guard_ranges.tsv`). The transform is weaker than requested on repressive marks: a requested +1 log2 gave +0.58 (`tables/guard_shift.tsv`).

## 3. Breakdown by mark group

Gap for each mark group (left-out mean minus fitted mean, from `tables/per_library.tsv`; group sizes are small, so each row is a direction only):

| mark group | left-out, fitted libraries | squared error over variance: baseline | draw alone | draw with anonymous targets | PIT deviation: baseline | draw alone | draw with anonymous targets |
|---|---|---|---|---|---|---|---|
| sharp active | 27, 28 | 0.163 | 0.114 | -0.022 | 0.0115 | 0.0141 | 0.0123 |
| broad active | 10, 10 | 0.271 | 0.120 | 0.014 | 0.0101 | 0.0168 | -0.0015 |
| repressive | 7, 7 | 0.204 | 0.199 | 0.129 | 0.0031 | 0.0108 | -0.0416 |
| accessibility | 3, 3 | 0.336 | 0.027 | 0.166 | 0.0543 | 0.0323 | 0.0603 |

Paired change on validation libraries, arm minus baseline (`tables/paired.tsv`; SE in parentheses):

| mark group | libraries | squared error over variance: draw alone | draw with anonymous targets | PIT deviation: draw alone | draw with anonymous targets |
|---|---|---|---|---|---|
| sharp active | 21 | -0.001 (0.024) | +0.034 (0.035) | -0.0101 (0.0039) | +0.0165 (0.0062) |
| broad active | 13 | -0.145 (0.081) | -0.195 (0.117) | -0.0122 (0.0042) | +0.0050 (0.0097) |
| repressive | 6 | 0.000 (0.008) | +0.016 (0.015) | +0.0055 (0.0036) | +0.0026 (0.0054) |
| accessibility | 1 | +0.002 | +0.028 | -0.0240 | +0.0183 |

Repressive marks got nothing from either arm on validation libraries. This agrees with the guard: the transform moves the contrast of repressive libraries the least. Broad active marks carry the squared-error change of both arms.

## 4. Proposal

Do not add either arm to the recipe on this evidence.

- Draw with anonymous targets: drop. It removes the gap by removing what the model knew about fitted libraries. It gives no accuracy on libraries that the model never fitted, compared with the draw alone, and its calibration is worse on all three sets of libraries.
- Draw alone: keep the key in the code (off by default, bit-exact, tested), and treat it as a possible calibration aid. On validation libraries it lowered PIT deviation by 0.0088 (SE 0.0026) and CRPS by 0.014 (SE 0.006), and it halved the scale error part. This is a calibration gain that comes from the model and uses no scored experiment. It needs a second seed before it is a claim.

The result says something about the cause. No arm lets the model predict the strength of a library that it never fitted. The SD of the best single strength correction over left-out libraries is 0.55 log2 for the baseline, 0.62 for the draw alone and 0.67 for the second arm; over fitted libraries it is 0.11, 0.17 and 0.37 (`tables/per_library.tsv`). The second arm moved fitted libraries toward the state of left-out libraries. The strength of an unseen library is not in the inputs, and training on redrawn targets cannot put it there.

## 5. Next steps, ranked, with cost

Measured cost of one model on 12 CPUs: the draw alone trained in 3 h 50 min (46 CPU-h); the second arm took 5 h 23 min on a slower node (65 CPU-h); the forward passes and scoring of 138 libraries took about 6 CPU-h.

1. A second seed of the draw alone and of the fold baseline, same fold, scored on the same regions: about 52 CPU-h used for the draw model (reserve 68 with a 5 h limit) and about 30 CPU-h for the baseline (the sibling's model without the draw trained in 22 CPU-h), so about 80 CPU-h used and about 110 reserved. It answers whether the calibration gain on validation libraries is larger than the seed spread. This lead's cap is used up (186.25 of 200 CPU-h reserved), so this needs a new cap.
2. If the two seeds agree: train the draw alone on all training libraries with the frozen recipe and score the pilot board with three seeds, because the seed spread on that board is 0.032.
3. Optional, about 2 CPU-h: a transform for repressive marks that reaches the requested change (the present one reaches 58%).
4. A second seed of the second arm is not proposed (about 71 CPU-h used). Its failure on calibration is 2.4 to 5 SE on three independent sets of libraries.

An input that carries the strength of the target library is the remaining route to close the gap itself. That is a direction decision for the PI and is outside this lead.

## 6. Not determined

- Whether the 0.60 ratio of the draw alone in squared error over variance is real. The interval (0.37 to 0.80) covers both thresholds, and two libraries carry most of the change.
- Whether the calibration gain of the draw alone on validation libraries holds for a second seed.
- Whether the lower peak-band coverage of the draw alone (1.6 SE) is a seed effect.
- The effect of either arm on the pilot board and on the validation board. No board was run, by order.
- An unrelated test fails on this branch and on the branch point: `tests/test_minicandi_recipe_keys.py::test_defaults_are_bit_identical_to_the_tree_before`. It fails in the same way with this lead's dataset change reverted. It was not fixed here.

## Compute

Reserved 186.25 CPU-h of the 200 CPU-h cap (`JOBS.tsv`; 194.25 if the job that was cancelled while pending is counted). The second arm reached its 5 h limit at step 17,440 and finished after one resume from the checkpoint (23 min).

**TL;DR:** Neither arm passes the written rule. The draw alone leaves the gap between fitted and left-out libraries at 0.60 (squared error over variance) and 1.21 (PIT deviation) of the baseline gap. The draw with anonymous targets closes the gap (0.10 and 0.34) only by making fitted libraries as bad as left-out libraries, and its calibration is worse everywhere. The one positive result is that the draw alone is better calibrated on validation libraries (PIT deviation -0.0088, SE 0.0026; CRPS -0.014, SE 0.006); a second seed of it and of the baseline costs about 80 CPU-h and would tell whether that gain is real.
