# Why the predicted count distributions of miniCANDI are miscalibrated

Date: 2026-12-17. Diagnosis only. No model, recipe, training or scorer code was changed. No board row was stamped.

## Scope and terms

The model emits one negative binomial distribution per 25 bp bin and per assay. The distribution has a mean `mu` and a size `n`. The predicted variance is `mu + mu^2 / n`, so a small `n` gives a wide distribution.

The data are the 3 seeds of the train-only base run (`runs_t434/base_mm_nd_trainonly`) and their moment-matched ensemble, on 256 confirmation regions of 16,384 bins each. The targets are the validation libraries, each imputed from the other assays of its cell type.

- **PIT**: the probability integral transform, i.e. the position of the observed count inside its predicted distribution, from 0 to 1. A calibrated model gives uniform PIT values.
- **PIT deviation**: the mean absolute gap between the PIT curve and the uniform curve on 21 points. The board's headline is the mean over 9 assays of each assay's pooled value.
- **Coverage**: the share of observed counts inside the central 50%, 90% or 98% interval of the predicted distribution. Counts are discrete, so a calibrated model covers more than the nominal level. Each observed coverage is therefore compared with the coverage of one random draw from the predicted distribution ("calibrated value").
- **Oracle mean scale**: one multiplier per target, `sum(observed) / sum(predicted mean)`. It removes the error of the track's total and keeps `n`.
- **Seed noise floor**: the sample SD over the 3 seeds. Board values: PIT deviation 0.030 (SD 0.010), worst-stratum PIT deviation 0.089 (SD 0.004), predicted over replicate variance 2.45 (SD 0.32), count CRPS 1.169 (SD 0.022), with oracle-scaled part 1.149 (SD 0.015) and scale error 0.020 (SD 0.009). Source: `../icc/ICC.md`.

This job read 43 targets. The board scores 41 of them. The headline recomputed here is 0.0300 (SD 0.0104) against the board's 0.0302 (SD 0.0104).

## Files

| file | content |
|---|---|
| `diag_bins.py`, `job.sh` | per-bin statistics from the stored predictions (Fir job 11440389, 6 min 26 s on 8 CPUs = 0.86 CPU-h of 16 reserved) |
| `pit_shape.py` | shape of the scorer's own PIT curves (second method, no per-bin data) |
| `summarize.py` | compact tables `tables/summary_*.tsv` from the two above |
| `target_extremes.py` | per-target error at the two ends of the predicted mean, with library quality measures |
| `tables/by_stratum.tsv`, `per_target.tsv`, `pit_curves.tsv`, `n_factor_scan.tsv`, `count_histograms.tsv`, `posthoc_fit_ratio.tsv`, `base_view_depths.tsv`, `ensemble_check.tsv` | written by `diag_bins.py` |
| `tables/pit_shape_by_group.tsv`, `pit_shape_per_target.tsv` | written by `pit_shape.py` |

Compute used: 0.86 CPU-h of the 40 CPU-h limit. No other batch job was submitted.

## Findings

### 1. The predicted distributions are too narrow, by a small amount, and two methods agree

Table: `tables/summary_headline.tsv`, `tables/by_stratum.tsv` (group `ALL_BINS`, stratum `all`), `tables/pit_shape_by_group.tsv`.

| measure, all bins pooled | seed 0 | seed 1 | seed 2 | ensemble | calibrated value |
|---|---|---|---|---|---|
| coverage of the central 50% interval | 0.711 | 0.715 | 0.712 | 0.726 | 0.742 |
| coverage of the central 90% interval | 0.941 | 0.943 | 0.940 | 0.952 | 0.961 |
| coverage of the central 98% interval | 0.983 | 0.986 | 0.983 | 0.989 | 0.993 |
| counts above the predicted 99th percentile | 1.52% | 1.18% | 1.63% | 1.02% | 0.61% |
| counts above the predicted 99.9th percentile | 0.46% | 0.25% | 0.46% | 0.21% | 0.06% |
| predicted variance over observed squared error | 0.88 | 0.68 | 0.59 | 0.83 | 1 |
| PIT curve, share in the central 90% (scorer curves) | 0.874 | 0.878 | 0.875 | 0.889 | 0.900 |
| PIT curve narrowness score (above 0 = too narrow) | +0.010 | +0.009 | +0.010 | +0.005 | 0 |

The first method is interval coverage from the per-bin job. The second method is the shape of the scorer's own PIT curves. Both methods give the same direction for every seed and for the ensemble. The distributions are too narrow. The gap is 2 points at the 90% level and 3 points at the 50% level.

The direction is not the same for every library. A scan of one common factor on `n` per target (`tables/per_target.tsv`, column `best_log2_n_factor`) found that 47% to 63% of the targets need a smaller `n` and 26% to 42% need a larger `n` (`tables/summary_scale.tsv`). One global widening is therefore not the remedy.

### 2. The error is at the two ends of the predicted mean; the middle is calibrated

Table: `tables/summary_by_mean.tsv` (from `by_stratum.tsv`). Values are seed 0 / seed 1 / seed 2 / ensemble.

| predicted mean per bin | share of bins | observed mean over predicted mean | 90% coverage (calibrated value) | PIT deviation |
|---|---|---|---|---|
| below 0.05 | 6% | 5.5 / 2.5 / 5.5 / 2.5 | 0.91 / 0.95 / 0.92 / 0.95 (0.98) | 0.031 / 0.012 / 0.029 / 0.013 |
| 0.05 to 0.2 | 7% | 2.2 to 3.6 / 1.6 to 2.2 / 1.6 to 2.7 / 1.5 to 2.2 | 0.93 to 0.97 (0.98 to 0.99) | 0.024 to 0.051 |
| 0.4 to 3.2 | 50% | 0.97 to 1.13 / 1.00 to 1.08 / 1.05 to 1.08 / 0.98 to 1.06 | 0.95 to 0.97 (0.97) | 0.003 to 0.022 |
| 6.4 to 12.8 | 8% | 0.90 / 0.91 / 1.01 / 0.94 | 0.92 / 0.89 / 0.91 / 0.93 (0.93) | 0.070 / 0.062 / 0.012 / 0.037 |
| above 25.6 | 0.6% | 0.82 / 0.80 / 0.90 / 0.88 | 0.85 / 0.81 / 0.80 / 0.87 (0.91) | 0.123 / 0.109 / 0.107 / 0.084 |

- Where the model predicts almost no signal, the observed counts are 2.5 to 5.5 times the predicted mean. The PIT curve lies under the uniform curve at every point (`tables/pit_curves.tsv`), so the counts sit high in the predicted distribution. The model predicts 97.9% zeros there and 91.1% are observed (seed 0). Counts of 1, 2 and 3 are observed at 6.5%, 1.6% and 0.5% against 2.0%, 0.1% and 0.0% predicted (`tables/count_histograms.tsv`).
- Where the model predicts a strong signal, the observed counts are 10% to 20% below the predicted mean when all libraries are pooled, and the counts sit low in the predicted distribution.
- Half of the bins, with a predicted mean from 0.4 to 3.2, are calibrated: PIT deviation 0.003 to 0.022.

The genomic strata of the board show the same thing. Promoters are the worst region stratum for 15 of the 22 assays. The mean over the 9 headline assays of the promoter PIT deviation is 0.081 / 0.078 / 0.071 for the seeds and 0.074 for the ensemble, against 0.026 for all regions (`tables/pit_shape_by_group.tsv`). The counts at promoters sit low in the predicted distribution (shift score -0.020 to -0.029). The board's worst-stratum value of 0.089 is mostly this promoter error.

### 3. The error at the two ends is a property of each library, in both directions

Table: `tables/per_target_extremes.tsv` (script `target_extremes.py`).

The table keeps the 34 or 35 targets with at least 0.5% of their bins in each band. The ratio of observed to predicted mean in the high band (predicted mean above 6.4) has a median near 1 over the targets (0.97 to 1.01) and an SD of 0.50 to 0.61 in log2 units. That SD is a factor of 1.4 to 1.5 up or down per library. Half of the libraries have peaks that are too high and half have peaks that are too low. The seed-to-seed SD inside one target is 0.21 log2 units, against 0.53 across targets. The error therefore belongs to the library, and a new seed does not remove it.

In the low band (predicted mean below 0.2) the ratio has an SD of 1.3 to 2.0 log2 units across targets, and 68% to 79% of the targets have more counts than predicted.

The model does not know how strongly a new library is enriched over its background. That uncertainty is shared by all bins of one track. A per-bin `n` learned on the training libraries does not hold it.

### 4. The error of the track total is one quarter of the headline, and half of it is seed noise

Tables: `tables/summary_headline.tsv`, `tables/summary_scale.tsv`.

| headline PIT deviation (9 assays) | seed 0 | seed 1 | seed 2 | seed mean (SD) | ensemble |
|---|---|---|---|---|---|
| as predicted | 0.0414 | 0.0212 | 0.0275 | 0.0300 (0.0104) | 0.0272 |
| after the oracle mean scale per target | 0.0261 | 0.0162 | 0.0221 | 0.0215 (0.0050) | 0.0188 |

The oracle mean scale removes 28% of the headline for a single seed and 31% for the ensemble. The mean absolute error of the track total is 0.11 to 0.14 log2 units for a seed (8% to 10%) and 0.10 for the ensemble. About 51% of the single-seed variance of that error is seed noise. The per-target PIT deviation correlates with the absolute scale error at 0.70, 0.70 and 0.31 for the three seeds.

For the count CRPS the same error is small: the scale error part is 0.020 (SD 0.009) of 1.169.

Scale and shape together: with the best common factor on `n` per target and no rescale, the mean per-target PIT deviation falls from 0.043 to 0.028 (34%). A residual stays after each oracle: 0.026 to 0.029 after the factor on `n`, and 0.031 to 0.037 after the mean scale. That residual is the shape error of findings 2 and 3, and one number per library does not remove it.

One library dominates one assay. The H3K27ac library ENCSR000AQW (cell-type code C12, Bernstein laboratory) has an oracle mean scale of 1.27 to 1.63 and a PIT deviation of 0.15 to 0.26. It sets the H3K27ac value (0.056 to 0.086), which is the largest of the 9 headline assays.

### 5. One negative binomial per bin is the wrong shape at a low mean; zero inflation is absent

Tables: `tables/by_stratum.tsv`, `tables/n_factor_scan.tsv`, `tables/count_histograms.tsv`.

- **Zero inflation**: absent in the pool. The observed zero share is 0.3407. The predicted share is 0.3413 / 0.3427 / 0.3463 for the seeds and 0.3436 for the ensemble. By stratum the zero gap follows the mean bias: fewer zeros than predicted at a low mean (0.91 against 0.98) and more zeros at a mean of 1.6 to 6.4 (0.186 against 0.157, and 0.057 against 0.037).
- **Upper tail**: too light. Counts above the predicted 99th percentile are 1.2% to 1.6% for a seed against 0.6% calibrated. Above the 99.9th percentile they are 0.25% to 0.46% against 0.06%, a factor of 4 to 8. The excess is largest where the predicted mean is below 0.2 (1.1% to 4.9% above the 99th percentile).
- **No value of `n` repairs the low end.** At a predicted mean below 0.2 the scan of `n` from 1/8 to 8 times the stored value moves the PIT deviation by less than 0.003. The extra variance of a negative binomial is `mu^2 / n`, which vanishes at a small mean. The uncertainty there is additive (a background level), and this family prices only multiplicative uncertainty.
- At a predicted mean above 1.6 the scan asks for `n` divided by 1.4 to 2.8 (seed 0) or 1.4 to 2 (ensemble). The PIT deviation at the best factor is still 0.01 to 0.06 above a mean of 3.2, so the mean bias remains.

### 6. By mark group, depth and zero truth

Tables: `tables/summary_by_mark_group.tsv`, `tables/summary_by_depth.tsv`. Ensemble values; the seeds agree in direction.

| mark group (targets) | mean per-target PIT deviation | 90% coverage (calibrated value) | predicted over half-pair variance | error of the track total, log2 |
|---|---|---|---|---|
| sharp active (23): H3K4me3, H3K4me2, H3K27ac, H3K9ac, H2AFZ, other acetylations | 0.037 | 0.953 (0.964) | 2.70 | 0.096 |
| broad active (13): H3K36me3, H3K79me2, H3K79me1, H4K20me1, H3K4me1 | 0.045 | 0.953 (0.955) | 2.68 | 0.131 |
| repressive (6): H3K27me3, H3K9me3 | 0.032 | 0.950 (0.960) | 1.33 | 0.062 |
| accessibility (1): DNase-seq | 0.040 | 0.935 (0.966) | 2.25 | 0.023 |

- Broad active marks have the largest error of the track total (0.12 to 0.20 log2 units by seed) and the largest PIT deviation. Their coverage is close to calibrated, so their error is a location error.
- Sharp active marks and DNase-seq are under-covered. Their error is a spread and shape error.
- Depth: the shallowest third of the libraries is close to calibrated (90% coverage 0.966 against 0.972, seed 0). The deepest third is under-covered (0.908 to 0.916 against 0.950 to 0.953) with 1.9% to 2.6% of counts above the 99th percentile. Shallow tracks are dominated by sampling noise, which the negative binomial prices by construction. The learned part of the spread is the weak part, and it shows in deep tracks.
- Zero against non-zero truth: a PIT split by the observed count is not a valid calibration test, because the PIT depends on that count by construction. The zero share by stratum is given in finding 5 in its place.

### 7. The value 2.45 for predicted over replicate variance is not over-dispersion

Table: `tables/summary_by_mean.tsv`, columns `pred_over_half_pair_var` and `sampling_share_of_sq_err`.

The denominator of that measure is the variance between the two halves of one library, i.e. sampling noise only. An imputation model must also price its error on the level of the signal. Sampling noise is 15% to 19% of the squared error of the predicted mean (22% to 24% as a mean over the headline assays). The ratio by stratum of the predicted mean (seed 0) is 0.19, 0.29, 0.48, 0.77 at a mean below 0.4, then 1.00 to 1.36 from 0.4 to 6.4, then 1.9, 4.1 and 15 above 6.4. The pooled 2.45 comes from the few high-signal bins. Below a mean of 0.4 the predicted variance is under the sampling noise alone, because the mean is too low there. The total predicted variance is 59% to 88% of the squared error, so the model is under-dispersed against its real error.

## Causes, ranked by evidence

| rank | cause | evidence | status |
|---|---|---|---|
| 1 | The model does not price the uncertainty of a library's enrichment strength (peak height over background). It is a track-level error shared by all bins. | Finding 3: SD of 0.5 log2 units across libraries in the high band, 1.5 in the low band; seed share small. Finding 6: deep libraries are under-covered. | supported |
| 2 | The predicted background is too empty, and the negative binomial cannot widen at a low mean. | Findings 2 and 5: observed over predicted mean 2.5 to 5.5 below a mean of 0.05; no factor on `n` helps. | supported |
| 3 | The track total has an error of 8% to 10%, half of it seed noise. | Finding 4: 28% of the headline; the ensemble lowers it. | supported |
| 4 | `n` is too large where the predicted mean is above 1.6. | Finding 5 scan; the forbidden recalibration arm fitted a coefficient of variation of the ratio of 0.44 to 0.74 in the middle and upper strata (`tables/posthoc_fit_ratio.tsv`), i.e. a size of about 2 to 5, against a stored geometric mean of 6.7 to 12. | supported, same direction by two methods |
| 5 | The likelihood gives little weight to the bins that carry the error. | Bins with a predicted mean above 6.4 are 9% to 10% of the bins, 16% to 19% of the likelihood and 78% to 83% of the squared error (`tables/summary_by_mean.tsv`). | supported as a contributor |

Causes tested and rejected:

- **Clamps on `n`**: the head clamps `n` to the range 0.001 to 10,000 (`tools/minicandi/components.py`, `NBHead`; `tools/minicandi/mm_head.py`). The share of bins at a clamp is 0 to 0.0004% (`by_stratum.tsv`, `share_n_at_min`, `share_n_at_max`).
- **The ensemble inflates the variance**: the variance between the member means is 10.5% of the ensemble's extra variance. The ensemble has better coverage and a lower PIT deviation than every seed in the pool (0.0078 against 0.0095 to 0.0177). The ensemble's `n` and mean equal the recomputed moment match exactly (`tables/ensemble_check.tsv`).
- **The likelihood is dominated by low-signal bins**: bins with a predicted mean below 0.8 are 30% of the bins and 13% to 15% of the likelihood.
- **Depth or processing mismatch between training and validation**: the median log2 depth is 25.17 for 272 training libraries and 25.38 for 37 validation libraries. Single-ended libraries are 250 of 272 against 36 of 37. Read length 36 is 199 of 272 against 28 of 37 (`tables/base_view_depths.tsv`).
- **`n` ignores depth**: the geometric mean of `n` is 3.9, 5.0 and 4.6 over the depth thirds. For a gamma-mixed rate the size does not change with depth, so a flat `n` is correct for that part. The uncertainty of the level is also independent of depth. This is not a cause.
- **Zero inflation**: finding 5.

## Model-side options

The forbidden recalibration arm is the reference ceiling: on seed 0 it moved the headline PIT deviation from 0.042 to 0.021 and the count CRPS from 1.190 to 1.136 (`../arms/fork13/ICC_DIST.md`). It is quoted as a ceiling only. Every option below changes what the model emits. The expected sizes are estimates from the oracle bounds above; none is measured.

| option | cause | measure it will move | expected size | cheapest test |
|---|---|---|---|---|
| A. A mixture head: 2 or 3 negative binomial components per bin with free weights, or one component plus an additive background term in the mean | 1, 2 | PIT deviation below a mean of 0.4 (0.02 to 0.05 now); counts above the 99th percentile (1.2% to 1.6% now, 0.6% calibrated); promoter PIT deviation (0.074) | up to the ceiling for the shape part; headline 0.030 to about 0.020 | Freeze the trunk and train the new head only on the training libraries. Score on the pilot chromosomes with `diag_bins.py`. One short run per seed. |
| B. Train the spread on libraries the mean did not see: fit `n` on held-out training libraries (cross-fitting over libraries), or weight the imputation task in the size part of the loss | 1, 4 | 90% coverage in the deepest third of libraries (0.91 now, 0.95 calibrated); predicted variance over squared error (0.59 to 0.88 now) | coverage gap closed by half; headline 0.030 to about 0.025 | First a forward pass only: compare the stored `n` on the same training bins when the target is imputed and when its own reads are an input. A large gap confirms the cause with no training. |
| C. A term in the loss for the track total, e.g. the existing multi-scale likelihood (`loss_multiscale`, off in this run) or a likelihood of the window sum | 3 | CRPS scale error (0.020, SD 0.009); headline PIT deviation | at most the oracle: 0.030 to 0.0215, and CRPS -0.02 | A flag-only retrain on the pilot chromosomes with `loss_multiscale` set, 3 seeds. |
| D. A loss that gives every bin of a track the same weight on the mean (`loss_bin_equal`, exists, off in this run) | 5 | observed over predicted mean above 6.4 (0.80 to 0.90 pooled) | unknown; the per-library spread of finding 3 will remain | A flag-only retrain on the pilot chromosomes, 3 seeds. |
| E. Distill the 3-seed ensemble into one model, or keep the ensemble as the product | 3, 2 | headline PIT deviation; low-mean ratio (5.5 to 2.5) | measured for the ensemble itself: 0.0302 to 0.0264 on the board, inside one seed SD | none needed for the ensemble; one retrain for the distilled model |

Order by expected gain per cost, as intent: B's forward-pass check first (no training), then A with a frozen trunk, then C as a flag-only run.

## Not determined

1. **Is the gap a generalization gap from training libraries to validation libraries?** The stores hold validation targets only. The training log gives a training loss of 1.07 to 1.14 per bin over the last tenth of training and 1.249 to 1.251 on held-out positions of the training libraries (`log.jsonl` of each seed on Fir). The two use different batches, so the gap of 0.11 to 0.18 is weak evidence. A prediction store for imputed training libraries, scored by `diag_bins.py`, will answer it.
2. **Does a recorded quality measure of the library explain the per-library error?** The fraction of reads in peaks is recorded for none of the 43 targets. The strand cross-correlation measures are recorded for 10. No correlation was significant at that size (`tables/per_target_extremes.tsv`).
3. **Does `n` differ by training task?** One head serves imputation, correction and same-view targets. The per-task `n` was not read; option B's check does it.
4. **The H3K27ac library ENCSR000AQW**: its scale error of 27% to 63% was not explained. Its processing was not inspected.
5. **Cell-type names**: the measurement table holds cell-type codes only. No per-cell-type breakdown is reported in the prose for that reason; `by_stratum.tsv` has the rows (`cell:` groups).
6. **The forbidden arm's strata** are defined on a different scale (the depth-free core) than the strata used here. The comparison in cause 4 is therefore of direction and rough size only.
7. The held-out loss was still falling at the end of training (1.2536 to 1.2511 over the last 4,000 steps). The gain from longer training was not measured.

## Decisions made in this diagnosis

| date | choice | options | reason |
|---|---|---|---|
| 2026-12-17 | Mark groups set in `summarize.py`: repressive = H3K27me3, H3K9me3; broad active = H3K36me3, H3K79me2, H3K79me1, H4K20me1, H3K4me1; accessibility = DNase-seq; sharp active = the rest | use the table's three classes; define four groups | the table has no repressive class and the question asked for four groups |
| 2026-12-17 | No PIT split by zero or non-zero truth | split; replace by the zero share per stratum | the PIT is a function of the observed count, so the split is not a calibration test |
| 2026-12-17 | `target_extremes.py` ran on the Fir login node (a few seconds, one 4.7 MB file) | batch job; login node | no batch job was needed for a read of one small file |
| 2026-12-17 | No further batch job | more per-bin statistics; stop | the first job answered the five questions at 0.86 CPU-h |

**TL;DR:** The distributions are too narrow by a small amount (90% coverage 0.94 against 0.96 calibrated; headline PIT deviation 0.030, seed SD 0.010), and interval coverage and PIT shape agree on that direction. The middle half of the bins is calibrated. The error sits at the two ends of the predicted mean: the predicted background is 2.5 to 5.5 times too empty, and the peak height is wrong by a factor of about 1.4 up or down per library. The clamps on `n`, the ensemble, zero inflation and a depth mismatch are not causes. The cause with the most evidence is that the model does not price the enrichment strength of an unseen library, and one negative binomial per bin cannot widen at a low mean. The next step with the lowest cost is a forward-pass check of `n` by task, then a mixture head trained on a frozen trunk.
