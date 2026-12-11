# Why miniCANDI's lead over the EIC p-value Average shrinks on the blind set

The analysis is descriptive only. No model was trained, no blind prediction was submitted, and no choice was made on blind numbers. The model is the capped miniCANDI blind entry (seed 0). The Average is the EIC p-value Average entrant (`/project/def-maxwl/mforooz/EIC_REPRO/inputs/average_test/<track>.bigwig` on Nibi). gwcorr is the genome-wide Pearson r over the 23 chromosomes. "Difference" means model gwcorr minus Average gwcorr for each target. Every interval is a paired bootstrap over targets: 10,000 resamples, seed 0, from `tools/t406/common.paired_bootstrap` for medians. Rank correlations use the same resampling scheme. Code: `tools/t406/blindset_diag.py`. Rebuild with `bash runall.sh`.

## Blind truth versions

Four blind truth versions are scored here. The definitions come from the PI's report (`/scratch/maxwl/epi_imputation/s04/code/report/report.md`, Nibi):

| name | what it is | n |
|---|---|---|
| MOESM2 | original 2019 truth | 51 |
| MOESM3 | original truth, quantile-normalized (the PI's rebuild with ENCODE pseudoreplicated peaks) | 51 |
| single-end | single-end reprocessing, not normalized | 48 (no ATAC-seq) |
| MOESM4 | single-end reprocessing, then quantile-normalized | 51 |

- Quantile normalization replaces each truth value with a level of a fixed per-assay reference, so it caps the maximum.
- MOESM2 and MOESM4 model and Average scores come from the board tables. MOESM3 and single-end scores were recomputed here.
- The recomputation matched the board exactly for both predictions on MOESM2 and for the Average on MOESM4. The maximum absolute difference was 0 (`checks.tsv`).
- The MOESM4 board scores the model entry after its own quantile normalization ("QN with own peaks", `score_entry.py`). This analysis scored the raw entry. So the recomputed model on MOESM4 differs from the board: median 0.3775 against 0.3665.

## Results by set

Source: `set_summary.tsv`. "Gap of medians" is median model minus median Average. "Median difference" is the median of the per-target differences, with its interval.

| set | n | model | Average | gap of medians | median difference [95 % interval] |
|---|---|---|---|---|---|
| validation, dense inputs | 43 | 0.599 | 0.482 | +0.117 | +0.070 [+0.021, +0.089] |
| validation, sparse inputs | 43 | 0.556 | 0.482 | +0.075 | +0.025 [+0.010, +0.072] |
| paired-end hold-out fold | 14 | 0.461 | 0.424 | +0.036 | +0.024 [+0.001, +0.040] |
| blind, MOESM2 | 51 | 0.357 | 0.397 | -0.040 | -0.018 [-0.037, +0.004] |
| blind, MOESM3 | 51 | 0.432 | 0.456 | -0.023 | -0.014 [-0.030, +0.029] |
| blind, single-end | 48 | 0.356 | 0.368 | -0.012 | +0.008 [-0.001, +0.030] |
| blind, MOESM4 | 51 | 0.367 | 0.385 | -0.018 | -0.015 [-0.037, +0.011] |

- The brief's validation numbers (0.599 against 0.482) are from the dense-input board. The sparse-input board was thinned to match blind input counts, and it is the fair comparison. Its lead is +0.075, not +0.117.
- On every blind truth the per-target median difference interval includes 0. The blind "loss" to the Average is a tie within noise, and the paired median is closer to 0 than the gap of medians.

## 1. Where the model loses on the blind board, and how much each assay costs

Source: `q1_blind_by_assay.tsv`. "Gap if tied" is the MOESM2 gap of medians recomputed after the group's model scores are set equal to the Average's.

| assay | n | median difference, MOESM2 | median difference, MOESM4 | MOESM2 gap if tied (now -0.040) |
|---|---|---|---|---|
| H3K27me3 | 9 | -0.030 [-0.127, +0.026], 2 better | -0.057 [-0.159, -0.020], 1 better | +0.013 |
| H3K36me3 | 8 | -0.012 [-0.022, +0.004] | -0.016 [-0.030, -0.007] | -0.040 |
| H3K9me3 | 9 | +0.000 [-0.053, +0.041] | -0.006 [-0.057, +0.024] | -0.040 |
| H3K4me1 | 7 | +0.104 [-0.048, +0.112] | +0.059 [-0.035, +0.069] | -0.056 |
| H3K27ac | 7 | +0.066 [+0.005, +0.073] | +0.118 [-0.007, +0.153] | -0.034 |
| H3K4me3 | 5 | -0.068 [-0.089, -0.037], 0 better | -0.047 [-0.053, -0.026], 0 better | -0.040 |
| DNase-seq | 3 | -0.386 [-0.389, -0.051] (descriptive, n = 3) | +0.301 [+0.256, +0.314] (descriptive, n = 3) | -0.040 |
| ATAC-seq | 3 | -0.048 [-0.103, +0.004] (descriptive, n = 3) | +0.013 [-0.039, +0.029] (descriptive, n = 3) | -0.040 |
| broad histone (class) | 33 | -0.008 [-0.030, +0.026] | -0.020 [-0.037, -0.006] | +0.013 |

- The broad histone marks set the blind median. They are 33 of 51 targets. If they tied, the MOESM2 gap would change from -0.040 to +0.013. Within them, only H3K27me3 has that effect alone. On MOESM3 and MOESM4 the broad class loses with an interval below 0 (-0.021 [-0.050, -0.005] and -0.020 [-0.037, -0.006]).
- H3K4me3 loses on all 5 targets on both truths (-0.068 and -0.047).
- DNase-seq dominates the sum of differences (69 % of the MOESM2 sum). It does not move the median, because tying it leaves the gap at -0.040.
- The model wins on H3K27ac on MOESM2 (+0.066 [+0.005, +0.073]). Every other assay with a positive median has an interval that includes 0.

## 2. What predicts the model-minus-Average difference

Source: `q2_property_rho.tsv` (Spearman rho with the difference, bootstrap interval) and `q2_strata.tsv`. Pooled = sparse validation + hold-out fold + blind MOESM2, 108 targets. "Within set" centers the property and the difference at each set's median first, so a property that only marks the set drops out.

| property | pooled rho | within-set rho |
|---|---|---|
| truth depth, log10 reads | -0.28 [-0.46, -0.09] | -0.04 [-0.23, +0.16] |
| covariates out of the training range (count) | -0.26 [-0.45, -0.07], n 93 | +0.12 [-0.10, +0.34] |
| Average's own gwcorr | -0.30 [-0.45, -0.13] | -0.40 [-0.54, -0.23] |
| truth variance share of its top 0.01 % bins | -0.30 [-0.47, -0.11] | -0.21 [-0.40, -0.02] |
| truth top-1 % signal share (peakiness) | -0.19 [-0.37, -0.01] | -0.20 [-0.37, -0.01] |
| accessibility assay | -0.22 [-0.38, -0.02] | -0.19 [-0.36, -0.00] |
| broad histone assay | -0.08 [-0.27, +0.11] | +0.01 [-0.20, +0.21] |
| number of inputs | +0.07 [-0.14, +0.27] | +0.08 [-0.13, +0.29] |
| number of same-class inputs | +0.15 [-0.06, +0.34] | +0.14 [-0.06, +0.33] |

- Depth and covariate shift separate the sets, not the targets. Their within-set rho is 0 within noise. The blind truths are deeper and out of the training range on read length, lab and platform. Within the blind set neither property predicts the difference (MOESM2 rho -0.12 and +0.13, both intervals across 0).
- Paired-end truth is not testable. It is fully confounded with the set: all 65 fold and blind targets are paired-end, and 0 of 43 validation targets are marked paired-end in the measurements table. The covariate-shift report counts 2 validation targets as paired-end; this disagreement was not resolved.
- Two properties hold within sets. First, the model loses most where the Average is already good (rho -0.40). Part of this is a regression artifact, because the Average's gwcorr is a term of the difference. Second, the model loses where the truth's variance sits in a few extreme bins (rho -0.21). This matches the blind anatomy: the model's peaks are too low.
- Input count works differently by set. On sparse validation, single-input targets lose the lead: median difference +0.003 [-0.026, +0.067] for 18 targets, against +0.061 [+0.010, +0.108] for 17 targets with 2 or 3 inputs. On blind MOESM2 the single-input targets have -0.020 [-0.039, +0.027] (22 targets), and the 2-3 input targets have +0.000 [-0.030, +0.005] (21 targets). The input count does not rank blind targets (rho -0.09 [-0.36, +0.22]).
- Not testable: FRiP, NSC and RSC are empty for nearly all targets in the measurements tables (n at most 11).

## 3. The DNase-seq flip between MOESM2 and MOESM4

Sources: `q3_dnase_tracks.tsv` (one row per track and truth), `q3_variants_by_class.tsv`, `q4_worst_chrom.tsv`, and `pi_truth_pairs_access.tsv` (the PI's own truth-pair table, read only).

| | C12 | C31 | C38 |
|---|---|---|---|
| MOESM2 truth maximum | 10,700 | 62,795 | 46,345 |
| single-end truth maximum | 122 | 127 | 111 |
| MOESM2 truth: variance share of top 0.01 % bins | 0.48 | 0.74 | 0.69 |
| single-end truth: same share | 0.08 | 0.08 | 0.12 |
| Average maximum / 99.99th percentile | 42,500 / 354 | same | same |
| model maximum / 99.99th percentile | 105 / 39 | 130 / 36 | 88 / 37 |
| MOESM2: model r / Average r | 0.501 / 0.552 | 0.439 / 0.827 | 0.410 / 0.796 |
| MOESM2, top 0.01 % truth bins removed: model / Average | 0.536 / 0.622 | 0.658 / 0.643 | 0.571 / 0.647 |
| MOESM2: Average covariance share in top 0.01 % bins | 0.47 | 0.74 | 0.70 |
| MOESM2: share of the model-minus-Average r on chr1 | 1.02 | 1.20 | 1.06 |
| MOESM3: model r / Average r | 0.494 / 0.466 | 0.594 / 0.466 | 0.499 / 0.456 |
| single-end: model r / Average r | 0.788 / 0.370 | 0.771 / 0.390 | 0.756 / 0.456 |
| MOESM4 (raw model): model r / Average r | 0.706 / 0.386 | 0.716 / 0.415 | 0.671 / 0.475 |
| MOESM2, oracle quantile map: model / Average | 0.480 / 0.788 | 0.814 / 0.877 | 0.710 / 0.831 |
| Spearman r, MOESM2 truth vs single-end truth | 0.61 | 0.65 | 0.61 |

Answer:

1. **The MOESM2 DNase truth has a different scale and construction.** Its -log10 p values reach 10,700 to 62,795. The single-end reprocessing peaks at 111 to 127. A few extreme bins carry 48 % to 74 % of the MOESM2 truth's variance, and for all three tracks all of the Average's advantage sits on chr1 (shares 1.02, 1.20 and 1.06).
2. **The Average wins because it has the same extremes at the same bins.** It was built from 2019 training DNase tracks with the original processing, so its maximum is 42,500. It hits 92 % to 98 % of the truth's top 1,000 bins. The model's maximum is about 100, because its own count-to-p conversion matches the single-end construction.
3. **Normalization alone removes most of the flip.** On MOESM3 (original truth, normalized, maximum capped at 3,544), the model already leads on all 3 tracks: +0.043 [+0.029, +0.128]. This interval is descriptive only, because a bootstrap over 3 tracks has little meaning. Single-end reprocessing then gives the model a large lead (+0.381 [+0.300, +0.418] over 3 tracks, also descriptive only). The two truth constructions also disagree beyond the tails: their Spearman r is only 0.61 to 0.65.
4. **Transform to match MOESM2.** A monotone transform cannot close the gap. The oracle quantile map fits the model's ranks to the scored truth's values. It is an upper bound, and it reaches a median of 0.710 against the Average's 0.796. A fair version would map the model output to the value distribution of the training DNase tracks under the original processing. It is derivable from training data only, so it is fair. It would also re-create the extreme values that the corrected boards (MOESM3, MOESM4) remove, and it cannot place spikes the model does not rank at the top. It does not move the blind median (section 1).
5. **The same effect is weaker on the whole board.** On MOESM2, the difference with log1p-transformed tracks is +0.014 [+0.003, +0.042], against -0.018 for the raw Pearson r. The accessibility class's truth has a median variance share of 0.41 in its top 0.01 % bins, against 0.09 for the broad marks.

## 4. Is the blind gap concentrated or broad?

Sources: `q4_concentration.tsv`, `q4_per_chrom.tsv`, `q4_worst_chrom.tsv`.

- **By target, it is moderately concentrated.** On MOESM2, 29 of 51 targets are negative. The worst 3 targets hold 41 % of the negative difference mass, and the worst 10 hold 71 %. Drop the 3 worst targets (2 DNase-seq, 1 H3K27me3) and the gap of medians changes from -0.040 to +0.011. On MOESM4, drop the 3 worst and it changes from -0.018 to +0.008. The paired median difference moves less: from -0.018 to -0.008 (MOESM2).
- **By chromosome, it is broad.** Only 2 of 23 chromosomes have a MOESM2 median per-target difference with an interval below 0, and both are small: chr5 (-0.017 [-0.042, -0.003]) and chr19 (-0.029 [-0.036, -0.000]). chr1 carries the largest mean contribution (-0.020), and it comes from the accessibility tracks: chr1 is the worst chromosome for all 6 DNase-seq and ATAC-seq tracks. Over all 51 targets the worst chromosome varies (chr19 for 12 targets, chr1 for 9, chr20 for 7, chr12 for 6).

## Ranked leads

The ranking uses the blind breakdowns above. A lead is adopted only if it passes its validation gate. Each lead is validated on validation data only, before any blind score.

1. **Close the broad-histone deficit, H3K27me3 first.** Expected effect: the broad class's paired median difference is -0.020 [-0.037, -0.006] on MOESM4 and -0.021 [-0.050, -0.005] on MOESM3. Both intervals are below 0. On MOESM2 the broad deficit is within noise: -0.008 [-0.030, +0.026]. So a fix that makes the broad marks tie the Average would raise the paired median by about +0.02 on the normalized boards. (The gap of medians moves more, from -0.040 to +0.013 on MOESM2, but that statistic changes sign when the 3 worst targets are dropped, so it is not used as the effect.) The broad marks are 33 of 51 blind targets, and their sparse-validation lead is only +0.010 [-0.030, +0.066]. Candidate fixes: the mean-scale conversion fix, which gains most on broad marks, and less smoothing. Validation: the 19 broad targets of sparse validation and the 6 broad targets of the paired-end fold, with the paired interval above 0. Cost: a conversion fix needs only re-scoring. A smoothing change needs a retrain (about 230 CPU-h, like the fold model).
2. **Score the MOESM4 entry raw, without our own quantile normalization.** Expected effect: about +0.011 on the MOESM4 median (0.3775 against 0.3665). The paired median is +0.016 [+0.007, +0.020], and the raw entry is better on 41 of 51 targets. This is seen on blind, so it must not be adopted from these numbers. Validation: score the paired-end fold model raw and after quantile normalization against the fold's normalized-truth analog (14 targets). Cost: re-scoring only, under 5 CPU-h.
3. **Raise peak height in heavy-tailed truths (peak recalibration).** The difference falls with the truth's top-0.01 % variance share within sets (rho -0.21 [-0.40, -0.02]), and blind peaks are too low. Expected effect: small, +0.005 to +0.02, as the earlier validation results suggest: the oracle monotone map gained +0.005 and clipping at q99.9 gained +0.017 (`../DIAGNOSIS.md` section 3, from `../anatomy/anatomy_val.tsv`). Validation: fit the recalibration on training tracks only, then score sparse validation and the fold. Cost: low, re-scoring only.
4. **Strengthen single-input targets.** On sparse validation, single-input targets lose the lead (+0.003 against +0.061 for 2-3 inputs), and 22 of 51 blind targets have one input. On blind the input count does not rank targets, so the expected effect is uncertain: 0 to +0.02. Validation: the 18 single-input sparse-validation targets. Cost: a retrain with heavier input dropout (about 230 CPU-h).
5. **Match the original DNase-seq scale (MOESM2 only).** Quantile-map the DNase output to the training DNase value distribution. Expected effect on the median gap: about 0, because DNase-seq does not set the median. It can raise the DNase-seq mean on MOESM2 by up to about 0.3, and it is likely to hurt on MOESM3 and MOESM4. Validation: leave one cell out over the training DNase tracks. Only one validation DNase target exists, and the fold has none. Cost: low. This lead is the lowest because it fits a construction artifact that the corrected boards remove.

## Runs and cost

`JOBS.txt`: Nibi array 29955094 (51 tasks) and collect job 29955096, 52 of 52 COMPLETED, 14.2 CPU-h (sacct ElapsedRaw × AllocCPUS). Fir truth job 9568205: 9 min 13 s × 4 CPUs = 0.6 CPU-h. The lines that start with `cancelled_` were cancelled while pending and never ran.

## Not checked

- The similarity of each target cell's inputs to the training pool was not computed. The Average's own gwcorr stands in for it.
- The MOESM3 truth is the PI's rebuild. The organizers did not release it.
- The 0-versus-2 paired-end count for validation was not resolved.
- The `checks.tsv` row `model_raw_minus_board` reuses the columns: `max_abs_diff` = median of the paired raw-minus-board difference, `n_over_0_002` = targets where the raw entry is better, `median_board` and `median_recomputed` = the 2.5 % and 97.5 % interval bounds.
