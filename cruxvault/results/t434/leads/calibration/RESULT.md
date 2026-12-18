# Calibration lead: a new output head on the frozen model

Date: 2026-12-18. Model: the train-only base run, seeds 0, 1 and 2, frozen. No model, training,
recipe or scorer code was changed. No board row was stamped. No validation experiment was used to
fit or to choose anything.

## 1. The answer

A new output head trained on the training libraries does not improve the calibration on the
validation libraries: every head ties with the unchanged head on every board measure, and the
head that the selection rule chose on seed 0 moved the pooled calibration error by -0.0006 (SD of
the difference over 3 seeds 0.0007, seed SD of the measure 0.010). The forward-pass check explains
the tie: on training libraries that are hidden and imputed, the unchanged head is already
calibrated (90% interval coverage 0.971 against 0.969 for a calibrated model), and the errors that
the diagnosis found (a background 2.5 times too empty, a 90% coverage 1 to 2 points too low) appear
almost only on the validation libraries (on seeds 1 and 2 the held-out training libraries are
under-covered by 0.1 to 0.4 points, against 1.1 to 2.4 points on the board). The miscalibration is therefore a gap between libraries the
trunk has seen and libraries it has not seen, and a head fitted on seen libraries cannot learn it;
the head must be fitted on libraries that the trunk never saw in training.

Terms. The model emits one negative binomial distribution per 25 bp bin, with a mean and a size;
a small size gives a wide distribution. The **PIT** (probability integral transform) is the
position of the observed count inside its predicted distribution; the **PIT deviation** is the
mean absolute gap between the PIT curve and the uniform curve on 21 points. **Coverage** is the
share of observed counts inside a central interval; its **calibrated value** is the coverage of one
random draw from the predicted distribution, which is the right reference for discrete counts.
**CRPS** is the continuous ranked probability score of the count distribution (lower is better);
its **oracle-scaled** part is the CRPS after the best single rescale of the track, and the **scale
error** is the rest. **Imputation**: the library is hidden and predicted from the other assays of
its cell. **Denoising**: half of the library's own reads are among the inputs.

## 2. Comparison on the board's measures

256 confirmation regions, 41 imputation targets (the 43 validation targets less one defective
library and one target with a defective input), values are the mean over the 9 scorable assays, as
the frozen scorer aggregates. Table: `tables/board_compare.tsv` (script `summarize_scores.py`).
The selected head is the 3-component mixture with the mean held (see section 2.2).

| measure (direction) | unchanged head, seed mean (seed SD) | selected head, seed mean | difference per seed (0, 1, 2) | mean difference (SD of the difference) | verdict |
|---|---|---|---|---|---|
| pooled PIT deviation (down) | 0.0302 (0.0104) | 0.0295 | -0.0004, -0.0014, -0.0001 | -0.0006 (0.0007) | tie |
| worst-stratum PIT deviation (down) | 0.0885 (0.0040) | 0.0901 | +0.0006, +0.0061, -0.0020 | +0.0016 (0.0041) | tie |
| coverage of the 50% interval | 0.707 (0.009); calibrated 0.738 | 0.703; calibrated 0.744 | -0.010, -0.001, -0.002 | -0.004 (0.005) | tie, wrong direction |
| coverage of the 90% interval | 0.942 (0.007); calibrated 0.960 | 0.936; calibrated 0.961 | -0.011, -0.006, -0.001 | -0.006 (0.005) | tie, wrong direction |
| coverage of the 98% interval | 0.984 (0.004); calibrated 0.993 | 0.982; calibrated 0.993 | -0.005, -0.002, +0.001 | -0.002 (0.003) | tie |
| counts above the predicted 99th percentile | 1.51% (0.35%); calibrated 0.61% | 1.70%; calibrated 0.63% | +0.45%, +0.19%, -0.06% | +0.19% (0.26%) | tie, wrong direction |
| count CRPS (down) | 1.172 (0.022) | 1.171 | -0.008, +0.008, -0.002 | -0.001 (0.008) | tie |
| count CRPS, oracle-scaled part (down) | 1.152 (0.015) | 1.160 | +0.009, +0.013, +0.000 | +0.007 (0.006) | tie |
| count CRPS, scale error (down) | 0.019 (0.009) | 0.012 | -0.017, -0.005, -0.002 | -0.008 (0.008) | tie |
| predicted mean: track total over the unchanged total | 1 | 0.9999 | -0.0001, -0.0001, 0.0000 | -0.0001 (0.0001) | unchanged |
| predicted mean: mean absolute log ratio per bin | 0 | 0.00001 | | | unchanged |

The selected head holds the mean by construction, so the mean prediction and the validation
leaderboard track are not changed (correlation of log(1 + mean) with the unchanged mean: 1.0000).

### 2.1 All four heads, seed 0 only (one seed gives a direction, not a measured gain)

| head | pooled PIT deviation | worst-stratum PIT deviation | 90% coverage | above 99th percentile | count CRPS | oracle-scaled | scale error | track total over unchanged |
|---|---|---|---|---|---|---|---|---|
| unchanged | 0.0420 | 0.0932 | 0.936 | 1.83% | 1.192 | 1.163 | 0.029 | 1 |
| new size only, mean unchanged | 0.0403 | 0.0911 | 0.938 | 1.68% | 1.193 | 1.166 | 0.027 | 1 |
| additive background with its own size | 0.0411 | 0.0864 | 0.940 | 1.73% | 1.193 | 1.164 | 0.028 | 1.021 |
| 3-component mixture, free | 0.0407 | 0.0896 | 0.923 | 2.32% | 1.220 | 1.204 | 0.016 | 0.939 |
| 3-component mixture, mean held | 0.0416 | 0.0938 | 0.924 | 2.27% | 1.185 | 1.172 | 0.013 | 0.9999 |

Every difference on the pooled PIT deviation is under 0.002, against a seed SD of 0.010. The free
mixture lowered the track total by 6% and changed the mean per bin by a mean absolute log ratio of
0.20, so it would harm the leaderboard track; the background head raised the total by 2%.

### 2.2 The choice between heads on held-out training libraries

The heads were fitted on 190 training libraries and compared on 47 held-out training libraries
(every 5th library by assay and cell; 48 windows of 25.6 kb per library on chr1, chr8 and chr21,
none overlapping a confirmation region). The rule was fixed before any result: the lowest held-out
PIT deviation among heads whose held-out log-likelihood is not worse than the unchanged head's.
Tables: `tables/fit_seed{0,1,2}.json`.

| seed | unchanged: negative log-likelihood, PIT deviation | mixture, mean held | free mixture | background | size only | rule's choice |
|---|---|---|---|---|---|---|
| 0 | 1.558, 0.026 | 1.552, 0.014 | 1.557, 0.020 | 1.560, 0.027 | 1.561, 0.026 | mixture, mean held |
| 1 | 1.566, 0.023 | 1.587, 0.028 | 1.570, 0.026 | 1.561, 0.024 | 1.571, 0.025 | unchanged |
| 2 | 1.559, 0.018 | 1.562, 0.024 | 1.595, 0.032 | 1.575, 0.029 | 1.561, 0.020 | unchanged |

The gain of the mixture on seed 0 did not repeat on seeds 1 and 2. On those seeds no head beat the
unchanged head on held-out training libraries, so the rule keeps the unchanged head. Seeds 1 and 2
were scored on the board with the seed-0 choice, which was set before their fits were read.

### 2.3 Step 1: the same bins of the same library, imputed and denoised

Seed 0, 64 of the 256 confirmation regions (every 4th), 1,024 windows per library and condition,
46 training libraries and 43 validation libraries. The target is the second half of the library's
reads in both conditions; in denoising the first half is an input, and 25% of its bins are blanked
as in training. Tables: `tables/step1_by_group.tsv`, `step1_by_stratum.tsv`,
`step1_per_library.tsv` (script `summarize_step1.py`).

Ratio of the predicted size, denoising over imputation (geometric mean over bins; above 1 means the
imputed distribution is wider):

| predicted mean (imputation) | training, blanked bins | training, visible bins | validation, blanked bins | validation, visible bins |
|---|---|---|---|---|
| below 0.05 | 1.14 | 1.08 | 1.11 | 1.09 |
| 0.1 to 0.2 | 1.15 | 1.23 | 1.15 | 1.15 |
| 0.4 to 0.8 | 1.20 | 1.32 | 1.19 | 1.27 |
| 1.6 to 3.2 | 1.21 | 1.24 | 1.23 | 1.34 |
| 6.4 to 12.8 | 1.16 | 1.85 | 1.16 | 1.66 |
| above 25.6 | 1.05 | 1.98 | 1.07 | 2.15 |
| all bins | 1.19 | 1.27 | 1.19 | 1.27 |

The ratio of the predicted mean (denoising over imputation, all bins) is 0.96 for training and
0.97 for validation libraries, with a root-mean-square difference of 0.27 log2 units per bin.

- The model does widen the distribution when the library is hidden, by a factor of 1.2 to 1.3 on
  the size in most bins and by a factor of 2 where the library's own reads show a strong signal.
  The spread is therefore not copied from the denoising condition.
- In the imputation condition the spread is calibrated for training libraries and not for
  validation libraries. This is the comparison that carries the answer:

| imputation condition, seed 0 | training libraries (46) | validation libraries (43) |
|---|---|---|
| 90% coverage (calibrated value) | 0.971 (0.969) | 0.961 (0.970) |
| PIT deviation, all bins pooled | 0.007 | 0.012 |
| observed over predicted mean, predicted mean below 0.05 | 0.99 | 2.57 |
| observed over predicted mean, predicted mean 0.05 to 0.1 | 1.15 | 2.20 |
| observed over predicted mean, predicted mean 12.8 to 25.6 | 0.93 | 0.75 |
| 90% coverage, predicted mean 12.8 to 25.6 (calibrated value) | 0.917 (0.916) | 0.869 (0.916) |

- The predicted size itself is close for the two sets (geometric mean 3.3 for training and 3.8 for
  validation libraries). The model predicts the same spread for a library it has seen and for one
  it has not seen, and that spread is right only for the first.

## 3. By mark group

Step 1, ratio of the size (denoising over imputation, all bins) and the calibration of the
imputation condition, seed 0 (`tables/step1_by_group.tsv`):

| mark group | training: libraries, size ratio, 90% coverage (calibrated) | validation: libraries, size ratio, 90% coverage (calibrated) |
|---|---|---|
| sharp active (H3K4me3, H3K4me2, H3K27ac, H3K9ac, H2AFZ, other acetylations) | 31, 1.21, 0.973 (0.970) | 23, 1.24, 0.960 (0.971) |
| broad active (H3K36me3, H3K79me2, H3K79me1, H4K20me1, H3K4me1) | 8, 1.41, 0.973 (0.970) | 13, 1.30, 0.965 (0.967) |
| repressive (H3K27me3, H3K9me3) | 4, 1.22, 0.974 (0.972) | 6, 1.17, 0.955 (0.970) |
| accessibility (DNase-seq) | 3, 1.32, 0.942 (0.959) | 1, 1.39, 0.953 (0.972) |

DNase-seq is the one group that is under-covered on training libraries as well.

Step 2 on the board, all scored targets of each group, mean over 3 seeds, unchanged head against
the mixture with the mean held (`tables/by_group.tsv`; seed SD of the unchanged head in brackets):

| mark group (targets) | PIT deviation per target | 90% coverage (calibrated 0.955 to 0.966) | above 99th percentile | count CRPS |
|---|---|---|---|---|
| sharp active (21) | 0.041 (0.005) to 0.045 | 0.946 to 0.937 | 1.45% to 1.74% | 0.918 (0.009) to 0.916 |
| broad active (13) | 0.052 (0.004) to 0.051 | 0.939 to 0.935 | 1.33% to 1.63% | 1.425 (0.045) to 1.392 |
| repressive (6) | 0.035 (0.005) to 0.032 | 0.939 to 0.937 | 1.69% to 1.81% | 1.118 (0.047) to 1.118 |
| accessibility (1) | 0.042 (0.021) to 0.049 | 0.928 to 0.932 | 1.61% to 1.46% | 1.079 (0.051) to 1.050 |

No group shows a difference above its seed SD. By stratum of the predicted mean
(`tables/by_mean_stratum.tsv`), the mixture lowered the PIT deviation above a predicted mean of
25.6 on all three seeds (0.137, 0.119, 0.119 to 0.058, 0.058, 0.052) and raised it between 0.4 and
0.8 (0.006, 0.004, 0.003 to 0.017, 0.010, 0.004); that stratum holds about 19 times more bins, so the
pooled value did not move. Below a predicted mean of 0.05 nothing changed (observed over predicted
mean 5.5, 2.4, 5.4 for both heads), because the training libraries show no such error to learn
from.

## 4. What this means for the recipe and the model (proposal)

1. No change to the recipe. No head from this lead should be adopted: all tie, and two of the four
   move the mean.
2. A head or a loss term fitted on libraries that the trunk has trained on cannot repair the
   calibration, whatever its form. This also applies to the two other model-side options of the
   diagnosis that reweight the same training targets.
3. The calibration must be learned on libraries that the trunk did not see. The direct way is
   cross-fitting: train the trunk with a set of training libraries (whole cell and assay pairs)
   left out, predict them, and fit the spread or the mixture head on those predictions. This uses
   training data only and fits nothing on a scored experiment, so it respects both PI rules. It is
   a proposal; the PI decides.
4. The two-component shape is still the right family for the low end (the diagnosis showed that no
   size repairs it). This lead shows only that the training libraries hold no signal to fit it.

## 5. Next steps, ranked, with cost

1. Cross-fitted head on one fold: retrain one seed with about one fifth of the training libraries
   left out as targets, extract their features, fit the four heads on them, score on the board
   with the scripts of this lead. About 63 CPU-h for the trunk and 25 CPU-h for extraction, fit
   and scoring. The check before the fit costs 3 CPU-h more: the left-out training libraries must
   show the validation errors (background ratio near 2.5, 90% coverage 1 to 2 points low). If they
   do not, the gap is between training and validation data, and no fold will help.
2. Done, see section 7: the answer is "seen against unseen". The original text of this step
   follows. A cheaper forward-pass check of the same question, about 5 CPU-h: a run folder whose name says that it
   trained on training plus validation libraries is on the cluster (its content was not read). If the validation libraries are
   calibrated under that run, the gap is "seen against unseen" and step 1 is worth its cost.
3. If step 1 works on one fold: all five folds on the pilot chromosomes, so that every training
   library gets an unseen prediction, about 5 x 63 CPU-h, then a head trained inside the model.
4. Stop head-only work on the frozen model. It is finished for this question.

## 6. Not determined

1. Whether a cross-fitted head closes the gap. Nothing here measures it.
2. Settled by section 7: the gap is "seen against unseen library" (one seed of each run).
3. The background, size-only and free-mixture heads were scored on the board for seed 0 only. On
   seeds 1 and 2 only their held-out training results exist.
4. Step 1 used seed 0 only, 64 regions, and the half-depth layout. The training libraries of
   step 1 are mostly libraries the heads were later fitted on.
5. The count CRPS here is on a random subsample of 100,000 bins per target, with the oracle scale
   fitted on 5,000 of them. For the unchanged head the subsample gives 1.192, 1.149, 1.175 against
   the board's 1.190, 1.146, 1.172 on all bins. Differences between heads are paired on the same
   bins.
6. The accessibility group is one validation library.
7. Held-out training results come from 48 windows per library on chr1, chr8 and chr21, and the
   board from the confirmation regions. The two are not the same positions.

## 7. Follow-up: is the gap "seen against unseen library"? Yes

Ordered by the parent agent after the first report; forward pass only, 11.7 CPU-h reserved, 6.3
used. The check repeats the imputation condition of step 1 (same 64 confirmation regions, same 46
training and 43 validation libraries, same inputs, second half of the reads as the target) under
two frozen runs, seed 0 of each: the training-only run, and the run that trained on the training
plus the validation libraries. Tables: `tables/seen_vs_unseen.tsv`, `tables/seen_per_library.tsv`
(script `summarize_seen.py`).

The run record of the second run (`run.json` in its seed folders on the cluster; seeds 0, 1 and 2
exist) differs from the training-only run in three configuration keys and in nothing else: it
trains on the validation libraries, it carries the flag that permits this, and its cross-cell
average input also sums the validation libraries. Steps (20,000), windows (160,000), tables and
all other keys are equal. It dropped the two defective experiments from training. Neither run
excluded the confirmation regions from training. Nothing blind was opened.

Validation rows below hold 41 libraries (the 43 less the defective library and the target with a
defective input, as on the board).

### 7.1 Calibration

| imputation condition, seed 0 | training libraries, training-only run | training libraries, run trained on both | validation libraries, training-only run (unseen) | validation libraries, run trained on both (seen) |
|---|---|---|---|---|
| 90% coverage (calibrated value) | 0.971 (0.969) | 0.967 (0.970) | 0.960 (0.970) | 0.971 (0.971) |
| 90% coverage minus calibrated value | +0.002 | -0.002 | -0.010 | +0.000 |
| pooled PIT deviation, all bins | 0.0073 | 0.0039 | 0.0114 | 0.0007 |
| PIT deviation per library, mean | 0.0138 | 0.0159 | 0.0327 | 0.0130 |
| observed over predicted mean, predicted mean below 0.05 | 0.99 | 1.02 | 2.59 | 0.86 |
| observed over predicted mean, predicted mean 12.8 to 25.6 | 0.93 | 0.97 | 0.72 | 0.96 |
| 90% coverage at 12.8 to 25.6 (calibrated value) | 0.917 (0.917) | 0.882 (0.916) | 0.865 (0.918) | 0.883 (0.916) |

- The training-only column for validation libraries repeats step 1 (0.961, 2.57, 0.012 there on 43
  libraries).
- Once the trunk has trained on the validation libraries, they are calibrated: the coverage gap
  goes from -0.010 to 0.000, the pooled PIT deviation from 0.0114 to 0.0007, and the per-library
  PIT deviation from 0.033 to 0.013, which is the level of the training libraries (0.014 to
  0.016). The per-library PIT deviation fell for 32 of the 41 libraries (mean change -0.020,
  standard error 0.005).
- The background error is gone (2.59 to 0.86) and so is the peak error (0.72 to 0.96).
- The gap is therefore "seen against unseen library". A difference between the training and the
  validation data sets would have stayed after training on them, and nothing of it stayed.
- Remaining gap, seen against seen: none on the pooled measures. One residual is shared by both
  sets and so is not a seen-against-unseen effect: under the run trained on both, the 90% coverage
  at a predicted mean of 12.8 to 25.6 is 0.88 against 0.92 calibrated for training and validation
  libraries alike. DNase-seq stays under-covered in every column (training-only run: 0.942 against
  0.959 on 3 training libraries; run trained on both: 0.942 against 0.973 on the 1 validation
  library).

### 7.2 Mean accuracy

Per library: Pearson correlation of the predicted mean with the observed count over all bins, the
same on log(1 + x), and the mean squared error over the variance of the observed counts. Values are
means over libraries; the last column is the paired change inside each library between the two
runs, with its standard error.

| measure | library set | training-only run | run trained on both | paired change (standard error), share of libraries that improved |
|---|---|---|---|---|
| Pearson correlation | training (46) | 0.655 | 0.654 | -0.001 (0.003), 61% |
| Pearson correlation | validation (41) | 0.631 | 0.658 | +0.028 (0.005), 90% |
| Pearson correlation, log(1 + x) | training | 0.613 | 0.615 | +0.002 (0.002), 61% |
| Pearson correlation, log(1 + x) | validation | 0.573 | 0.604 | +0.031 (0.006), 95% |
| squared error over variance | training | 0.587 | 0.584 | -0.003 (0.014), 54% |
| squared error over variance | validation | 0.689 | 0.575 | -0.113 (0.030), 83% |
| squared error, log(1 + x) | training | 0.225 | 0.219 | -0.006 (0.003), 78% |
| squared error, log(1 + x) | validation | 0.245 | 0.211 | -0.035 (0.007), 88% |

- The same gap exists in the mean. Under the training-only run the unseen validation libraries
  are below the seen training libraries by 0.024 in correlation, 0.040 in log correlation, and
  0.10 in squared error over variance. Training on the validation libraries removes the whole
  difference (validation 0.658 against training 0.654), and leaves the training libraries
  unchanged.
- The size: an unseen library costs about 0.03 of correlation and about 16% of the squared error
  (0.689 against 0.575). The squared error moves more than the correlation, so a large part of the
  loss is the level and the peak height of the track, which a correlation does not see. This is
  the same quantity that the calibration errors at the two ends of the predicted mean measure.
- By mark group, the paired gain on validation libraries is largest for the broad active marks
  (squared error over variance 0.776 to 0.600; correlation 0.609 to 0.646) and the repressive
  marks (0.865 to 0.801; 0.407 to 0.453), and smaller for the sharp active marks (0.595 to 0.499;
  0.703 to 0.722).

### 7.3 Verdict and limits

The calibration gap is a seen-against-unseen gap, and it closes fully when the trunk has trained
on the library. The same gap exists in the mean accuracy, at about 0.03 of correlation and 16% of
the squared error per library. This supports the proposal of section 4, and it gives the size of
the ceiling: the calibration of a seen library is what a method that predicts the level of an
unseen library correctly could reach.

Limits.
1. One seed of each run. The paired standard errors are over libraries, not over seeds.
2. "Seen" here means the trunk trained on the library's counts, at these positions too, because no
   run excluded the confirmation regions. The check does not separate "seen library at other
   positions" from "seen library at these positions". For the training libraries of the
   training-only run the same holds, so the two seen columns are comparable.
3. The run trained on both also has a cross-cell average input that includes validation libraries
   of other cell types, and it spreads the same number of steps over more libraries. The unchanged
   accuracy of the training libraries (paired change -0.001 in correlation) says that these two
   changes alone move little.
4. The target is the half-depth second half of the reads, not the full library, and the 64 regions
   are a quarter of the board's regions.
5. How much of the validation leaderboard deficit this gap explains is not measured. The measures
   here are per-bin count correlation and squared error on confirmation regions, not the
   leaderboard's genome-wide measures, and the leaderboard's rivals are also scored on unseen
   libraries. The gap bounds what better generalization to an unseen library could gain; it is not
   a gain that a fair entry can take by training on validation.
6. The defective validation library, which neither run trained on, is not a usable control: it is
   one library with almost no low-mean bins.

## 8. Follow-up: one fold of training libraries left out of the trunk

Approved by the PI (one fold, one seed). The trunk was retrained with seed 0 and the base
configuration, with 47 of the 237 training libraries left out. Call this model the fold trunk.
Tables: `tables/fold_by_role.tsv`, `tables/fold_fitted_vs_left_out.tsv`,
`tables/fold_per_library.tsv`, `tables/fold_board.tsv`, `tables/fold_accuracy.tsv`,
`tables/fit_fold0.json` (scripts `summarize_seen.py`, `summarize_fold.py`).

### 8.1 Design

- **Meaning of "left out".** A left-out library has the full status of a validation library: it is
  never a loss target, never an input in training, and it is not summed into the cross-cell
  average input. Every view of the library (pooled, replicates, depth views) changed status, 352
  table rows in all. Reason: a library that still entered as an input or in the average would be
  partly seen, and the test needs libraries that the trunk has not seen at all, as validation
  libraries are.
- **The fold.** Chosen from the training metadata only: the training libraries sorted by mark
  group, cell type and assay, every 5th taken; a pick that would leave its cell type with fewer
  than 2 other training assays moves to the next library. Result: 47 libraries in 20 of 32 cell
  types; by mark group 3 of 14 accessibility, 10 of 54 broad active, 7 of 33 repressive, 27 of 136
  sharp active (`tables/fold0.tsv`; script `tools/t434/calib_fold.py`).
- **Everything else equal.** The run record of the fold trunk differs from the original in the
  path of the average input and in a comment key, and in no other key. 20,000 steps in 5 h 22 min
  (original 5 h 17 min), no resume.
- **Inputs at prediction time.** A left-out library is predicted from the remaining training
  libraries of its cell type (11.6 inputs on average, none of them left out). A validation library
  is predicted from the inputs of the board, as before; 36 of the 43 validation targets have at
  least one left-out library among their inputs (2.7 of 13.7 inputs on average), so under the fold
  trunk these inputs are libraries that the trunk never trained on.

### 8.2 Left-out training libraries show the validation errors

Imputation condition, the same 64 confirmation regions and measures as section 7, second half of
the reads as the target. "Fitted" libraries are 42 training libraries that the fold trunk trained
on (one or two per assay). Pooled rows pool the bins of all libraries of the column; per-library
rows give the mean over libraries with its standard error.

| fold trunk, seed 0 | fitted training libraries (42) | left-out training libraries (47) | validation libraries (41) |
|---|---|---|---|
| 90% coverage (calibrated value), pooled | 0.969 (0.968) | 0.958 (0.972) | 0.962 (0.970) |
| 90% coverage minus calibrated value, per library | +0.001 (0.002) | -0.014 (0.005) | -0.008 (0.005) |
| libraries below the calibrated coverage | 14 of 42 | 38 of 47 | 20 of 41 |
| PIT deviation, pooled | 0.0043 | 0.0113 | 0.0125 |
| PIT deviation per library | 0.0147 (0.0018) | 0.0271 (0.0040) | 0.0343 (0.0049) |
| observed over predicted mean, predicted mean below 0.05 (background ratio), pooled | 1.02 | 1.72 | 2.07 |
| observed over predicted mean, predicted mean 12.8 to 25.6 (peak ratio), pooled | 1.02 | 0.73 | 0.70 |
| 90% coverage at 12.8 to 25.6 (calibrated value), pooled | 0.923 (0.918) | 0.879 (0.919) | 0.855 (0.918) |
| Pearson correlation per library | 0.654 (0.022) | 0.594 (0.023) | 0.616 (0.025) |
| mean squared error over variance per library | 0.585 (0.027) | 0.801 (0.056) | 0.723 (0.056) |

- The left-out training libraries carry each validation error, with the same sign and a similar
  size: under-coverage (-0.014 against -0.008), background predicted too low (ratio 1.72 against
  2.07), peaks predicted too high (0.73 against 0.70), per-library PIT deviation 0.027 against
  0.034 (difference 0.007, standard error 0.006: a tie).
- Left-out against fitted: the per-library PIT deviation is 0.027 against 0.015 (difference 0.012,
  standard error 0.004, about 2.8 standard errors), and the coverage gap is -0.014 against +0.001.
- The fitted libraries stay calibrated under the fold trunk, as under the original trunk (pooled
  PIT deviation 0.0043 against 0.0073; background ratio 1.02 against 0.99).
- Second route, the same libraries in both states: 10 of the left-out libraries were also in the
  forward-pass set of the original trunk, where they were seen. Seen to left out: per-library PIT
  deviation 0.013 to 0.036 (+0.023, standard error 0.016), peak ratio 0.64 to 0.31 (-0.34, standard
  error 0.09), Pearson correlation 0.569 to 0.518 (-0.051, standard error 0.019). The 16 libraries
  that both trunks trained on did not move (PIT deviation +0.003, standard error 0.002; Pearson
  -0.011, standard error 0.009).
- The 3 left-out accessibility libraries are the worst group (90% coverage 0.872 against 0.969
  calibrated; pooled PIT deviation 0.086). The number of libraries is small.
- Per-library ratios are skewed (one validation library has a background ratio far above the
  others), so the table quotes pooled ratios; medians are in `tables/fold_fitted_vs_left_out.tsv`.

Verdict of 8.2: the validation errors are reproduced on training data alone. A method can
therefore be trained or chosen against left-out training libraries with no validation library.

`tables/fold_per_library.tsv` holds one row per library and trunk (assay, cell type, role, mark
group, coverage and its calibrated value, PIT deviation, the two ratios, the mean accuracy); role
`fold` marks the left-out libraries and role `train` the fitted ones.

### 8.3 A head fitted on the left-out libraries

The four head forms of section 2 were fitted on 35 of the left-out libraries (192 windows of
25.6 kb per library on chromosomes 1, 8 and 21, outside the confirmation regions) and compared on
the other 12 left-out libraries (`tables/fit_fold0.json`). No validation library entered.

| held-back 12 left-out libraries | unchanged head | size only | size and background | mixture | mixture, mean held |
|---|---|---|---|---|---|
| negative log-likelihood | 1.4706 | 1.4796 | 1.6132 | 1.5208 | 1.5195 |
| PIT deviation | 0.035 | 0.040 | 0.057 | 0.048 | 0.048 |
| 90% coverage (calibrated value) | 0.944 (0.967) | 0.950 (0.966) | 0.932 (0.965) | 0.928 (0.968) | 0.928 (0.967) |
| counts above the predicted 99th percentile | 1.63% | 1.38% | 1.18% | 2.39% | 2.27% |

The rule fixed before the results (lowest PIT deviation among heads whose likelihood is not worse
than the unchanged head) keeps the unchanged head: every head has a worse likelihood and a higher
PIT deviation. The correction learned on 35 unseen libraries does not transfer to 12 other unseen
libraries.

### 8.4 The board's measures

41 validation targets, 9 assays, aggregated as the board. The size-only head is shown as the
closest candidate, although the rule did not select it. The yardstick is the seed SD of the
original training-only model over its 3 seeds. No row is stamped.

| measure | original model, seed 0 (3-seed SD) | fold trunk, unchanged head | fold trunk, size-only head fitted on left-out libraries |
|---|---|---|---|
| pooled PIT deviation | 0.0420 (0.0104) | 0.0372 | 0.0318 |
| worst-stratum PIT deviation | 0.0932 (0.0040) | 0.0923 | 0.0880 |
| 90% coverage (calibrated 0.960) | 0.936 (0.007) | 0.941 | 0.951 |
| counts above the predicted 99th percentile (calibrated 0.61% to 0.66%) | 1.83% (0.35%) | 1.45% | 1.05% |
| count CRPS | 1.192 (0.022) | 1.217 | 1.219 |
| count CRPS, oracle-scaled | 1.163 (0.015) | 1.190 | 1.200 |
| scale error | 0.029 (0.009) | 0.027 | 0.019 |
| negative log-likelihood | 1.778 (0.034) | 1.763 | 1.768 |

- Size-only head against the unchanged head of the same trunk: pooled PIT deviation -0.5 seed SD,
  worst stratum -1.1, 90% coverage +1.5, counts above the 99th percentile -1.1, scale error -1.0,
  oracle-scaled CRPS +0.7 (worse), CRPS +0.1. Each calibration measure moves toward its calibrated
  value, and none moves by 2 seed SD. With one seed this is a direction and not a measured gain.
  The held-back left-out libraries pointed the other way (8.3), so the two readings disagree.
- Fold trunk against the original, unchanged head: the calibration measures tie (pooled PIT
  deviation -0.5 seed SD, coverage +0.8, above the 99th percentile -1.1).

### 8.5 The cost of 20% fewer training libraries

- Board: CRPS 1.217 against 1.192 (+1.1 seed SD); oracle-scaled CRPS 1.190 against 1.163 (+1.8
  seed SD).
- Per validation library, paired between the trunks on the 64 regions (41 libraries): Pearson
  correlation 0.631 to 0.616 (-0.015, standard error 0.005); the same on log(1 + x) 0.573 to 0.564
  (-0.009, standard error 0.008); mean squared error over variance 0.689 to 0.723 (+0.035,
  standard error 0.021). The loss is largest on the 13 broad active libraries (Pearson -0.025,
  standard error 0.014; error over variance +0.115, standard error 0.042) and small on the 21
  sharp active libraries (-0.009, standard error 0.005).
- For scale: training on the 43 validation libraries as well gained +0.028 in Pearson correlation
  (section 7.2). The fold cost is about half of that, in the other direction.
- Two causes are mixed in this cost and are not separated here: fewer training targets, and
  validation inputs that the fold trunk never trained on (8.1).

### 8.6 Not verified

- One fold and one seed. The seed SD of the fold trunk is not measured; the original's is the
  yardstick.
- Only the size-only head was scored on the board; the other three heads were scored on the
  held-back left-out libraries only.
- The fitted and the left-out libraries are different libraries; the same-library comparison has
  10 libraries.
- The forward-pass comparison uses half-depth targets on 64 of the 256 confirmation regions.
- A cross-fitted scheme over all 5 folds (every training library predicted by a trunk that did not
  see it) is not run.

## Verification by a second route

- The scoring code of this lead reproduces the board for the unchanged head: pooled PIT deviation
  0.04200, 0.02281, 0.02567 against the board's 0.0419954, 0.0228054, 0.0256748; worst stratum
  0.09318, 0.08630, 0.08614 against 0.0931827, 0.0862991, 0.0861403; per-assay CRPS on all bins
  equal to the stored per-assay values to 4 digits (`../../icc/ICC.md`, `../../icc/scores/`). The
  forward pass equals the stored predictions exactly (relative difference 0 in mean and size).
- "Calibrated on training, not on validation" holds by two routes with different libraries,
  positions and depth: step 1 (half-depth targets on confirmation regions, table in 2.3), and the
  held-out report of the fits (full depth, pilot chromosomes, 47 held-out libraries, three seeds:
  90% coverage minus its calibrated value +0.005, -0.001, -0.004, against -0.024, -0.011, -0.021
  on the board; counts above the 99th percentile 0.63%, 0.81%, 0.90% against 1.83%, 1.13%, 1.57%).
- "No head helps" holds on the board (section 2) and, without any validation library, on the
  held-out training libraries of seeds 1 and 2 (section 2.2).

## Files

| file | content |
|---|---|
| `../../../../../tools/t434/calib_head.py`, `../../../../../slurm/t434/calib_job.sh` | forward-pass check, feature extraction, heads, fit, scoring |
| `summarize_step1.py`, `summarize_scores.py`, `summarize_seen.py`, `summarize_fold.py` | the tables under `tables/` |
| `../../../../../tools/t434/calib_fold.py`, `tables/fold0.tsv`, `tables/libs_fold0.tsv`, `tables/fit_fold0.json`, `tables/fold_*.tsv` | the fold of section 8: its libraries, inputs, head fit and tables |
| `tables/libs.tsv` | the 43 validation and 237 training libraries with their imputation inputs |
| `tables/fit_seed{0,1,2}.json` | fit and held-out libraries, held-out results of every head |
| `DECISIONS.md`, `JOBS.tsv` | choices and jobs |

Per-target score files and the features stay on the cluster under
`/scratch/mforooz/t434/leads/calibration` (`scores/`, `feat/`, `heads/`, `step1/`).

Compute: 119.9 CPU-h reserved of 120 (the first cap), 58.2 CPU-h used; the follow-up of section 7
added 11.7 CPU-h reserved of 12 and 6.3 used. 36.3 CPU-h of the reserve went to
two failed probes and two scoring arrays that ended with no output.

The fold of section 8 reserved 104.9 CPU-h of 105 and used about 83 (training 66.6). About
4.6 CPU-h of forward passes were lost to an error of mine: two jobs wrote files with the same
names into one folder; the affected files were discarded and rerun.

**TL;DR:** A new head on the frozen model does not fix the calibration: four head forms, fitted on
training libraries in the imputation condition, all tie with the unchanged head on the board, and
the selected one moved the pooled PIT deviation by -0.0006 against a seed SD of 0.010. The
forward-pass check gave the reason: the unchanged head is calibrated on training libraries when
they are imputed, and the errors exist almost only on validation libraries, so training libraries that
the trunk has seen hold nothing to fit. The recipe stays as it is. The next test is a head fitted
on training libraries that the trunk never saw (cross-fitting), at about 90 CPU-h for one fold,
after a 5 CPU-h forward-pass check on the existing run that trained on the validation libraries. Update after the fold (section 8): with 47 training libraries
left out of the trunk, the left-out libraries show the validation errors (per-library PIT
deviation 0.027 against 0.015 for fitted libraries and 0.034 for validation libraries; background
ratio 1.72, peak ratio 0.73), so the errors can be measured and attacked on training data alone.
A head fitted on the left-out libraries is not the fix: no head passed the choice rule on the
held-back left-out libraries, and the closest one moved the board's calibration measures toward
calibration by 0.5 to 1.5 seed SD, which is inside the noise for one seed. Leaving 20% of the
libraries out cost 0.015 in Pearson correlation on validation.
