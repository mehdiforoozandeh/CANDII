# Cross-cell statistics as model inputs: result

Date: 2026-12-19. Sections "Decision rule" and "Second comparison" were committed before any
score was read and are unchanged, except for the dated amendment below them.

## 1. The answer

Neither statistic pair added value. The mean and standard deviation variant is a tie with the
unchanged model (correlation at 25 bp -0.0045 against a seed noise of 0.0027; verdict "no measured
value"). The median and interquartile range variant is slightly worse (-0.0082, 3.0 times the seed
noise; verdict "harms" under the rule, and 1.8 standard errors in the paired view). The new inputs
replace none of the gain of the ridge regression blend: each variant alone is about 0.04 below the
unchanged model with blend in correlation, and the blend adds the same gain to each variant as to
the unchanged model, so the ridge stays. Each variant has one seed, so each statement is a
direction and not a measured effect.

## The question

The model receives one cross-cell input per 25 bp position and per assay: the average of the
training tracks of that assay over the other training cell types. The PI asked whether a second
statistic of the same values adds value. Two variants are tested, each with one training run
(seed 0) of the unchanged recipe (20,000 steps):

- Variant A: mean and standard deviation across the other training cell types.
- Variant B: median and interquartile range (the 75th percentile minus the 25th percentile) across
  the other training cell types. The median replaces the mean.

## What was changed

- `tools/minicandi/cross_stats.py` (new file): the configuration key `cross_cell_stats`
  (`mean_std` or `median_iqr`), the builder of the statistics files, and the reader.
- `tools/minicandi/dataset.py`, lines 283, 735 to 736 and 1372 to 1378: with the key set, a window
  carries `avg` (mean or median) and `avg_spread` (standard deviation or interquartile range).
- `tools/minicandi/rungs/unet.py`, lines 131, 240 to 253 and 424 to 426: with the key set, the model
  has one more input reader, Linear(1, 8), on log(1 + spread), added to the per-assay features beside
  the reader of the average. It has 16 parameters. Its weights start at zero and its construction
  does not draw random numbers, so the other weights start exactly as in the unchanged model.
- `tests/test_minicandi_cross_stats.py` (new file): 7 tests.

The three rules of the existing average input hold for the new channels, and the code checks them:

1. The target cell type is left out of its own statistic. The existing average does this in
   `OnionDataset.average` (`tools/minicandi/dataset.py`): it reads the sum over all listed training
   experiments and subtracts the experiment of the window's own cell type. The new reader removes
   the same experiment. For the standard deviation it subtracts the experiment's square from a
   stored sum of squares. For the median and the quartiles it uses three stored order statistics
   (values at fixed ranks in the sorted list) per quartile; removing one value shifts the sorted list
   by one place above that value, so the result is exact. The tests compare both with a direct
   computation from the single tracks.
2. Training experiments only. The set of experiments is the list stored in the file of the existing
   average. The reader refuses a list with an experiment that is not a training track.
3. Same normalized space. The values are read counts times one million divided by the library
   depth, as for the average. The model applies log(1 + x) to each channel, as for the average.

With the key absent, nothing is built and no window changes: the bit-exactness gate
(`python tools/golden.py check`) gave 0 ULP, and the tests show equal weights, equal windows and,
for Variant A at the start of training, equal outputs.

## Decision rule (fixed before any score)

Data: the 43 validation experiments that have a model prediction; chromosomes 8 and 21 (see
Deviations); the model alone (no blend with the ridge regression); each track rendered at the
experiment's recorded processing. Baseline: the unchanged model, seeds 0, 1 and 2, same code path.

Measures per experiment: (1) the Pearson correlation of the rendered track with the measured track
at 25 bp; (2) the same after averaging both over blocks of 1 kb; (3) the squared error at both
resolutions.

For a set of experiments and one measure: the baseline value is the mean over the three seeds of
the mean over the experiments. The seed noise is the standard deviation (n - 1 form) of the three
per-seed means. The gain of a variant is its mean over the experiments minus the baseline value.
The change in squared error is the geometric mean over the experiments of the ratio of the variant's
squared error to the mean squared error of the three seeds.

A variant **adds value** if all of the following hold:
1. On all 43 experiments, its gain in correlation at 25 bp is above 2 times the seed noise.
2. In no mark group (sharp active, broad active, other acetylation and H2A.Z, repressive,
   accessibility) does it lose more than 2 times that group's seed noise in correlation, at 25 bp or
   at 1 kb.
3. In no mark group does its squared error rise by more than 5%, at 25 bp or at 1 kb.

A variant **harms** if, on all 43 experiments, it loses more than 2 times the seed noise in
correlation at 25 bp, or its squared error at 25 bp rises by more than 5%. Otherwise the verdict is
**no measured value**. Each variant has one seed, so each verdict is a direction, not a measured
gain. A secondary table gives the paired difference to baseline seed 0 (same starting weights and
same order of training windows) with its standard error over experiments.

## Second comparison: can the new input replace the ridge blend? (fixed before any score)

The PI's hope (2026-12-19): the new inputs give the cross-cell benefit that the blend with the
neighbor-cell ridge regression gives today, so that the blend can be removed. The ridge regression
is a linear model that predicts the target assay from the same cell type's other assays and from
other cell types. This comparison was added to the plan before any score existed.

Data: the same 43 validation experiments and chromosomes 8 and 21. Every track is rendered at the
tag cap of its run type (at most 30 million tags for ChIP-seq, 50 million for DNase-seq and
ATAC-seq), with no shrinkage (no multiplier fitted on any data). For the unchanged model (seeds 0,
1, 2) and for each variant, three forms are scored:

- (a) the model alone;
- (b) the plain blend at model share 0.25: expm1(0.25 log1p(model) + 0.75 log1p(ridge));
- (c) the mean-matched blend at model share 0.25: the same after the ridge track is multiplied by
  one number so that its mean equals the model's mean.

The ridge of each experiment is the one that the blend-fix lead refitted without the defective
library where such a refit exists, else the stored validation ridge. Both are read only. Nothing is
fitted here. An experiment without a ridge file is named and left out of forms (b) and (c).

Reported per variant, as the mean over experiments with its standard error (SE) over experiments,
for the correlation and the squared error (log ratio), at 25 bp and 1 kb, on all experiments and by
mark group:

1. variant alone minus baseline with blend (baseline = mean of the three seeds; for form (b) and
   for form (c)). This answers: does the new input replace the ridge?
2. variant with blend minus variant alone. This answers: what does the ridge still add?
3. For reference: baseline with blend minus baseline alone (what the ridge adds today).

Rule. **The ridge can be removed** for a variant if, on all 43 experiments at 25 bp and against
both blend forms: (i) the variant alone is not worse than the baseline with blend by more than 2 SE
in correlation and not worse by more than 2 SE in squared error; and (ii) the gain of the blend on
the variant (item 2) is inside 2 SE in correlation and in squared error. Otherwise the ridge
stays. One seed per variant: the verdict is a direction.

Limits stated in advance: squared error without shrinkage depends on track height, and the frozen
recipe fits a shrinkage factor per form on training libraries; this comparison does not. The means
for the mean-matched form are taken over chromosomes 8 and 21, not over the genome. The board value
is not computed.

## Amendment of 2026-12-19 (after the rules were written, before the final tables)

A diagnosis by another lead found, on the same 43 experiments, that peak height varies between
training runs by 26% to 47% at equal held-out loss, and that this height difference alone moves the
squared error of a single run. The coordinator set this rule for the present report: a squared
error difference of one run is reported with the median best slope beside it (the regression slope
of the measured track on the rendered track; 1 is the right height) or after height matching, and
a raw squared error of one run does not decide a rule.

Effect on the pre-written guards. (1) Rule 1, condition 3 (squared error up by more than 5% in a
mark group) and the squared-error clause of "harms" are reported but are provisional; they do not
decide a verdict. (2) Rule 2, the squared-error clauses are reported but do not decide. (3) A
height-free squared error is added to the tables: the squared error after the best linear rescaling
of the rendered track, which equals the variance of the measured track times (1 - r squared).
No verdict in this report changes under the amendment: both verdicts of rule 1 and both verdicts of
rule 2 follow from the correlation conditions alone.

## Deviations from the brief

- Scoring uses chromosomes 8 and 21, not chromosomes 1, 8 and 21. Chromosome 1 more than doubles
  the prediction cost, and the cap of 230 CPU-h (reserved time) does not hold two training runs
  plus predictions on three chromosomes. The embedding probe made the same choice.
- The projected board score is not computed (section 7).

## 2. Comparison tables (43 validation experiments, chromosomes 8 and 21)

Sources: `primary.tsv`, `verdict.tsv`, `ridge.tsv`, `ridge_verdict.tsv`, `height.tsv`,
`by_experiment.tsv` (script `analyze.py`, input `score/*.json`, written by `score_v.py` on Fir).

### 2.1 Rule 1: model alone, recorded processing

| Measure, all 43 | Baseline (mean of 3 seeds) | Seed noise | Mean + standard deviation | Median + interquartile range |
|---|---|---|---|---|
| Correlation, 25 bp | 0.5610 | 0.0027 | -0.0045 (-1.7 x noise) | -0.0082 (-3.0 x noise) |
| Correlation, 1 kb | 0.6902 | 0.0050 | -0.0056 (-1.1 x noise) | -0.0061 (-1.2 x noise) |
| Paired to baseline seed 0, correlation 25 bp (SE) | | | -0.0036 (0.0038) | -0.0073 (0.0040) |
| Experiments better than seed 0, correlation 25 bp | | | 18 of 43 | 16 of 43 |
| Squared error at best slope, 25 bp (SE) | | | +0.6% (1.0%) | +1.5% (0.6%) |
| Raw squared error, 25 bp (provisional) | | 0.13 in log units | -8% | -14% |
| Median best slope | 1.01, 0.77, 0.93 | | 0.77 | 0.88 |
| Held-out training loss | 1.2511 (seed 0) | | 1.2495 | 1.2512 |

Verdicts under the rule: mean + standard deviation, **no measured value**; median + interquartile
range, **harms**. The raw squared error differences are inside the seed noise (the three baseline
seeds differ by 0.13 in log squared error) and both best slopes are inside the range of the three
seeds, so the raw squared error carries no information here.

### 2.2 Rule 2: against the ridge blend, tag-capped rendering, correlation at 25 bp (SE over 43)

| Comparison | Plain blend | Mean-matched blend |
|---|---|---|
| Unchanged model with blend minus unchanged model alone (reference) | +0.035 (0.008) | +0.039 (0.008) |
| Mean + standard deviation alone minus unchanged model with blend | -0.039 (0.010) | -0.042 (0.010) |
| Mean + standard deviation with blend minus the same variant alone | +0.035 (0.009) | +0.039 (0.009) |
| Median + interquartile range alone minus unchanged model with blend | -0.043 (0.009) | -0.046 (0.008) |
| Median + interquartile range with blend minus the same variant alone | +0.039 (0.008) | +0.044 (0.008) |

Absolute values: unchanged model alone 0.561, with plain blend 0.597, with mean-matched blend
0.600; mean + standard deviation alone 0.558, with blend 0.593 and 0.597; median + interquartile
range alone 0.554, with blend 0.593 and 0.597. At 1 kb the result is the same: each variant alone
is 0.041 to 0.045 (SE 0.010 to 0.012) below the unchanged model with blend, and the blend adds
0.039 to 0.044 to each variant. The raw squared error differences (log ratio +0.05 to +0.07 for a
variant alone against the unchanged model with blend, SE 0.04 to 0.05) are inside 2 SE and are
provisional. All 43 experiments had a ridge file (11 refitted without the defective library, 32
stored). Verdict for both variants: **the ridge stays**.

**Can these inputs replace the ridge regression? No.** On all 43 validation experiments the blend
with the ridge regression raises the correlation of the unchanged model from 0.561 to 0.597
(+0.035, SE 0.008). A model that receives the standard deviation, or the median and the
interquartile range, reaches 0.558 or 0.554 alone, which is 0.039 or 0.043 below the unchanged
model with blend (4 to 5 standard errors). When the same blend is applied to the new models, it
adds +0.035 or +0.039, the same amount as before. So the new inputs carry none of the information
that the ridge regression adds. This agrees with an earlier result of the project: the gain of the
ridge comes from fitting the same cell type's other assays together with the cross-cell mean, not
from more detail about the spread across cell types.

## 3. Breakdown by mark group (model alone, difference to the mean of three seeds)

Each cell: difference, and in parentheses the difference divided by the seed noise of that group.

| Group (experiments) | Correlation 25 bp, mean + standard deviation | Correlation 25 bp, median + interquartile range | Correlation 1 kb, mean + standard deviation | Correlation 1 kb, median + interquartile range |
|---|---|---|---|---|
| Sharp active (12) | +0.002 (+1.1) | -0.006 (-3.8) | +0.006 (+2.2) | -0.004 (-1.6) |
| Broad active (13) | -0.003 (-0.9) | -0.003 (-0.9) | -0.003 (-0.4) | +0.004 (+0.5) |
| Other acetylation and H2A.Z (11) | -0.011 (-2.5) | -0.009 (-2.0) | -0.010 (-2.5) | -0.007 (-1.5) |
| Repressive (6) | -0.022 (-0.8) | -0.024 (-0.9) | -0.034 (-1.0) | -0.028 (-0.8) |
| Accessibility (1) | +0.078 (+0.7) | +0.003 (+0.0) | +0.038 (+1.0) | -0.014 (-0.4) |

Condition 2 of rule 1 fires for the mean + standard deviation variant in the other acetylation and
H2A.Z group (25 bp and 1 kb) and for the median + interquartile range variant in the sharp active
group (25 bp). Condition 3 (provisional after the amendment) fires for raw squared error in the
repressive group at 1 kb (+8.6% and +5.7%) and, for the mean + standard deviation variant, in the
sharp active group at 25 bp (+5.6%). The ridge blend helps every group for every model: its gain on
a variant is +0.015 to +0.024 for sharp active marks, +0.027 to +0.034 for broad active marks,
+0.054 to +0.059 for other acetylation and H2A.Z, and +0.055 to +0.065 for repressive marks.

### Peak height of the two runs (the open height check)

| Model | Median best slope | Mean correlation of the unrendered core | Median of the mean of the top 1% of the core |
|---|---|---|---|
| Baseline seed 0 | 1.008 | 0.5336 | 6.45 |
| Baseline seed 1 | 0.771 | 0.5326 | 7.20 |
| Baseline seed 2 | 0.929 | 0.5312 | 6.27 |
| Mean + standard deviation | 0.775 | 0.5411 | 7.13 |
| Median + interquartile range | 0.884 | 0.5245 | 7.05 |

Neither run shows the large shift of this week's other retrains (best slope about 0.67): both best
slopes and both peak heights lie inside the range of the three baseline seeds. The mean + standard
deviation run is at the tall end of that range, equal to baseline seed 1.

## 4. Second-route check of the headline number

The headline number is the correlation difference at 25 bp of the mean + standard deviation
variant, -0.0045. (a) An independent recomputation from the 43 raw score files, without
`analyze.py`, gives -0.00450. (b) Each chromosome alone agrees: chromosome 8 -0.0044, chromosome 21
-0.0048. (c) The route without the rendering code, the correlation of the unrendered core with the
measured track, does NOT agree in sign: +0.0086 for this variant (-0.0080 for the median +
interquartile range variant, which agrees). The height diagnosis explains a part of this: the
correlation of a linear core with a log-scale track rises when the core is taller, and this run is
at the tall end. So the sign of the small difference of the mean + standard deviation variant is
not established. The verdict "no measured value" holds under each route.

## 5. What this means for the recipe (a proposal)

Do not add either statistic pair to the recipe. Keep the ridge blend. The flag stays off by
default; the code can stay on its branch.

## 6. Next steps, ranked, with cost

1. None is recommended on this idea. A three-seed run of the mean + standard deviation variant
   would cost about 250 CPU-h and can only resolve a difference of about 0.003, which is too small
   to matter for the board.
2. If the PI wants one more probe of this family: give the model the cross-cell statistics of the
   OTHER assays that the target cell type lacks, or the per-cell-type values of the nearest cell
   types, because the ridge's gain comes from same-cell assays fitted with the cross-cell mean.
   This is a new design, about 110 CPU-h per variant and seed.
3. The projected board value was not computed (about 100 CPU-h more for chromosome 1 and the
   frozen scorer); with a correlation change of -0.004 to -0.008 it would not change the verdict.

## 7. What I could not determine

- The sign of the mean + standard deviation effect (section 4).
- A measured effect size: each variant has one seed.
- The projected board value, and any result on chromosome 1.
- Whether the two variants differ from each other: the median variant replaces the mean with the
  median, so its loss can come from the lost mean and not from the added interquartile range.
- Squared error conclusions (see the amendment).

## 8. Cost and failures

Reserved: 264.7 CPU-h (cap 230, raised to 265 by the coordinator for one rerun). Used: 153.8 CPU-h
(`sacct.txt`: elapsed time times CPUs of all 76 job records). Training took 2 h 57 min and 4 h 2
min of the 6 h 30 min limit. Failures: (1) the first two smoke jobs failed in 1 s because of my
scripting error (a variable that did not reach the cluster); (2) 16 of 22 prediction tasks hit
their time limit, because prediction with the new channels is slower and two nodes ran at half
speed; the finished experiments were kept and one rerun completed the rest. Every job is in
`JOBS.tsv`.

**TL;DR:** Giving the model the standard deviation, or the median and the interquartile range,
across the other training cell types did not help. On 43 validation experiments the correlation
changed by -0.0045 (a tie; seed noise 0.0027) and -0.0082 (slightly worse). Neither input replaces
the ridge regression blend, which still adds about +0.035 to +0.044 in correlation to every model.
The proposal is to keep the recipe as it is, keep the ridge blend, and not spend more compute on
this idea.
