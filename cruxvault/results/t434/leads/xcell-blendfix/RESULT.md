# A form of the cross-cell step that is safe for paired-end targets

Date: 2026-12-18. No model was trained. No blind data was read. Nothing ran on Nibi. No recipe file, board row or registration was changed. All scores are on the three pilot chromosomes (chr1, chr8, chr21).

## Terms

- **Core**: the predicted read density of a bin relative to the genome mean. By this definition its mean is 1, and it does not depend on depth, run type or deduplication.
- **Ridge**: the neighbor-cell ridge regression, a linear model that predicts the target assay from the same cell's other assays and from other cell types.
- **Plain blend**: today's cross-cell step, expm1(0.25 log1p(model core) + 0.75 log1p(ridge core)), then the model's rendering.
- **Shape-only blend**: the bins take the model's own core values in the rank order of the plain blend (heights from the model, order from the blend).
- **Mean-matched blend**: the ridge's core is multiplied by one number so that its mean equals the mean of the model's core; then the plain blend. It has no fitted parameter.
- **Core-space ridge**: the ridge refitted after every training count track is moved to the core scale (single-end deduplication inverted, fragment length normalized).
- **Height ratio**: standard deviation of the rendered track over that of the official track, before shrinkage. **Best slope**: the multiplier of the rendered track's deviation that fits the official track best. **Error**: squared error over the variance of the official track, at the form's shrinkage factor.
- **Shrinkage factor**: multiplies the deviation of a rendered track from its mean. Here it is always fitted on left-out training libraries by the recipe's rule, per form and per depth.
- **Left-out training library**: a training experiment that the fold model (one seed) never fitted. **Clean**: its ridge never read the defective library (see section 4).
- **Capped depth**: rendering at no more than 30 million tags (ChIP-seq) or 50 million (accessibility), the depth of the official tracks (diagnosis lead).
- **Board value**: the mean over 45 validation experiments of the capped combined rank among 11 entries; lower is better. **Projected**: computed on the pilot chromosomes and expressed in genome-wide board units by the ratio to the plain blend.

## 1. The answer

Yes, with weak evidence: the mean-matched blend keeps the whole validation gain of the plain blend (projected board value 0.233 against 0.256 at the recorded depth, and 0.241 against 0.255 at the capped depth; both differences are inside the noise) and removes most of the height loss on the paired-end H3K9ac validation experiment (height ratio 0.69 against 0.37 for the plain blend and 0.78 for the model alone). The evidence on paired-end targets is three experiments, which is fewer than five, and on them no single source of height was right every time. The shape-only blend is the form that cannot be harmed in height by the ridge, but it keeps only about half of the gain and it also keeps every height error of the model.

A correction to the premise of the task: the loss of correlation on the paired-end H3K9ac experiment was not a paired-end effect. It came from one defective input library. The loss of height is real and is not specific to paired-end targets.

## 2. Comparison tables

### 2.1 Validation, 41 single-end experiments (three-seed model, pilot chromosomes)

Difference to the plain blend, mean over experiments with SE. Source: `tables/stage2_summary.tsv`, `tables/val_stage2_per_library.tsv` (script `analyze2.py`).

| Form | Correlation, recorded depth | Error, recorded depth | Correlation, capped depth | Error, capped depth | Median height ratio (recorded, capped) |
|---|---|---|---|---|---|
| Plain blend (baseline) | 0.608 | 0.784 | 0.609 | 0.806 | 0.52, 0.40 |
| Model alone | -0.035 (0.009) | +0.066 (0.033) | -0.033 (0.009) | +0.017 (0.019) | 0.57, 0.47 |
| Shape-only blend | -0.015 (0.005) | +0.085 (0.046) | -0.014 (0.004) | +0.006 (0.024) | 0.57, 0.48 |
| Mean-matched blend | +0.004 (0.002) | +0.055 (0.076) | +0.003 (0.001) | +0.035 (0.075) | 0.60, 0.52 |
| Core-space ridge blend (33 of 41) | -0.002 (0.002) | +0.008 (0.026) | -0.001 (0.002) | +0.023 (0.024) | 0.56, 0.42 |

### 2.2 Projected validation board (45 experiments)

Each form uses its own training-fitted shrinkage factor. Paired SE is over the 43 experiments with a model prediction. Source: `tables/board_projected.tsv`.

| Form | Recorded depth | Difference to plain blend (SE) | Capped depth | Difference to plain blend (SE) |
|---|---|---|---|---|
| Plain blend (baseline, same code path) | 0.256 | 0 | 0.255 | 0 |
| Model alone | 0.307 | +0.054 (0.018) | 0.293 | +0.040 (0.020) |
| Shape-only blend | 0.275 | +0.020 (0.016) | 0.269 | +0.015 (0.015) |
| Mean-matched blend | 0.233 | -0.023 (0.019) | 0.241 | -0.015 (0.015) |
| Core-space ridge blend (35 experiments; plain blend on the other 8) | 0.268 | +0.016 (0.015) | 0.276 | +0.027 (0.018) |
| Plain blend only for broad active and repressive marks | 0.270 | | 0.263 | |

Noise. The chromosome-resampling noise of a board mean is 0.005. The projection adds error: the model alone projects to 0.307 here against its true board value of 0.296, an error of 0.012. That error is larger than the 0.004 of earlier projections, because this baseline uses training-fitted factors and refitted ridges for 11 experiments. A difference below about 0.02 is a tie. So: the mean-matched blend ties the plain blend and leans better; the shape-only blend ties it and leans worse; the model alone is worse.

Without any shrinkage the order changes at the recorded depth (plain blend 0.256, mean-matched 0.267, shape-only 0.314) and not at the capped depth (0.241, 0.238, 0.266). The mean-matched blend is taller, so it needs the shrinkage step or the tag cap.

### 2.3 Control set: 29 clean single-end left-out training libraries (fold model, one seed)

Difference to the plain blend (SE). Source: `tables/stage2_summary.tsv`.

| Form | Correlation, recorded | Error, recorded | Correlation, capped | Error, capped | Combined rank among 5 forms, capped |
|---|---|---|---|---|---|
| Plain blend | 0.495 | 0.861 | 0.495 | 0.862 | 3.10 |
| Model alone | -0.050 (0.011) | +0.172 (0.086) | -0.049 (0.011) | +0.059 (0.038) | +0.69 (0.43) |
| Shape-only blend | -0.016 (0.005) | +0.171 (0.098) | -0.016 (0.006) | +0.050 (0.045) | -0.28 (0.50) |
| Mean-matched blend | +0.005 (0.001) | +0.023 (0.025) | +0.004 (0.001) | -0.010 (0.016) | -0.93 (0.33) |
| Core-space ridge blend | +0.004 (0.003) | +0.007 (0.011) | +0.003 (0.003) | +0.008 (0.010) | 0.00 (0.36) |

### 2.4 Proxies for blind processing: the three paired-end experiments that no model fitted

Each cell: correlation, height ratio, error. Recorded depth first, capped depth second. Source: `tables/train_stage2_per_library.tsv`, `tables/val_stage2_per_library.tsv`.

| Experiment | Model alone | Plain blend | Shape-only blend | Mean-matched blend | Core-space ridge blend |
|---|---|---|---|---|---|
| H3K9ac, validation, 48.8 M tags, recorded | 0.752, 0.78, 0.53 | 0.772, 0.37, 0.71 | 0.747, 0.76, 0.53 | 0.764, 0.69, 0.53 | 0.791, 0.48, 0.63 |
| same, capped | 0.748, 0.49, 0.66 | 0.768, 0.24, 0.81 | 0.742, 0.48, 0.66 | 0.760, 0.43, 0.67 | 0.787, 0.30, 0.75 |
| H3K4me1, left-out training, 80.1 M, recorded | 0.500, 3.75, 2.46 | 0.563, 0.53, 0.80 | 0.585, 3.73, 2.64 | 0.583, 1.49, 0.78 | 0.564, 0.54, 0.79 |
| same, capped | 0.506, 1.49, 0.81 | 0.575, 0.24, 0.90 | 0.588, 1.48, 0.72 | 0.585, 0.62, 0.75 | 0.576, 0.25, 0.90 |
| DNase-seq, left-out training, 55.9 M, recorded | 0.623, 0.25, 0.82 | 0.776, 0.48, 0.58 | 0.626, 0.25, 0.81 | 0.776, 0.49, 0.58 | 0.789, 0.56, 0.53 |
| same, capped | 0.621, 0.23, 0.84 | 0.776, 0.43, 0.61 | 0.625, 0.23, 0.83 | 0.776, 0.44, 0.61 | 0.789, 0.50, 0.56 |

Readings.
- The mean-matched blend did not lose to the model alone in error on any of the three, at either depth (worst case +0.005). The plain blend lost on H3K9ac (+0.18, +0.14) and on H3K4me1 at the capped depth (+0.10).
- The shape-only blend equals the model in height by construction. On DNase-seq the model's height was four times too low and the form lost the whole gain of the blend (correlation 0.626 against 0.776). On H3K4me1 at the recorded depth it kept the model's 3.7-fold over-shoot.
- The height of the model alone was right in one of three (H3K9ac at the recorded depth). So "heights from the model" is not the safe side for paired-end targets in general.
- A fourth non-single-end experiment exists (H3K4me2, mixed run type, validation). Our rendering treats it as single-end and every form is 3 to 5 times too tall (2 to 2.5 times at the capped depth). It is not a clean proxy. On it the core-space ridge blend was best (error 2.3 against 3.9 for the plain blend, recorded) and the mean-matched blend was worst (6.1).

### 2.5 Where the gain of the plain blend comes from

- On the 43 single-end training libraries of stage 1 (ridges of 15 of them may have read the defective library), the plain blend gained +0.039 (0.010) in correlation over the model. The shape-only blend gained +0.029 (0.007). A blend applied only outside the model's top 5% bins gained 0.000 (0.004). So about three quarters of the correlation gain is the order of the bins, and all of it is in the high-signal bins. Blending only the low-signal part keeps nothing. Source: `tables/train_pilot_summary.tsv`.
- In board value the shape-only blend keeps less: 0.275 against 0.256 and 0.307 (recorded; 60% of the gain) and 0.269 against 0.255 and 0.293 (capped; 63%), by this projection. The design lead reports about 40% genome-wide. The remainder of the board gain is height.
- Gain of each form against the plain blend: shape-only blend, a loss of height information only (the order is the same); mean-matched blend, height only (+0.004 correlation); core-space ridge, height on non-single-end targets and nothing on single-end targets.

## 3. By mark group and run type (projected board value, training-fitted factors)

Source: `tables/board_projected.tsv`. n is the number of experiments in the group.

| Depth | Form | Sharp active (12) | Broad active (13) | Repressive (6) | Other acetylation and H2A.Z (11) | Accessibility (3) | Single-end (41) | Paired-end H3K9ac (1) |
|---|---|---|---|---|---|---|---|---|
| Recorded | Model alone | 0.224 | 0.407 | 0.346 | 0.242 | 0.375 | 0.295 | 0.450 |
| Recorded | Plain blend | 0.192 | 0.294 | 0.310 | 0.217 | 0.378 | 0.237 | 0.500 |
| Recorded | Shape-only blend | 0.220 | 0.328 | 0.332 | 0.216 | 0.375 | 0.262 | 0.383 |
| Recorded | Mean-matched blend | 0.216 | 0.246 | 0.292 | 0.167 | 0.375 | 0.215 | 0.408 |
| Recorded | Core-space ridge blend | 0.230 | 0.285 | 0.346 | 0.220 | 0.375 | 0.251 | 0.500 |
| Capped | Model alone | 0.241 | 0.353 | 0.306 | 0.250 | 0.375 | 0.279 | 0.500 |
| Capped | Plain blend | 0.227 | 0.258 | 0.283 | 0.232 | 0.378 | 0.241 | 0.500 |
| Capped | Shape-only blend | 0.226 | 0.287 | 0.318 | 0.238 | 0.375 | 0.255 | 0.500 |
| Capped | Mean-matched blend | 0.240 | 0.230 | 0.278 | 0.197 | 0.375 | 0.222 | 0.500 |
| Capped | Core-space ridge blend | 0.238 | 0.304 | 0.332 | 0.227 | 0.375 | 0.266 | 0.500 |

- The mean-matched blend gains on broad active marks and on the other acetylation marks. It loses on sharp active marks against the plain blend (0.216 against 0.192 at the recorded depth), where the plain blend's lower peaks help the over-tall single-end renderings.
- Accessibility has one experiment with a model prediction; the group cannot move.
- At the capped depth the paired-end H3K9ac experiment is at the worst rank (0.5) for every form, because the cap makes its rendering too low (height ratio 0.49 for the model alone). This agrees with the diagnosis lead.

## 4. Diagnosis: where processing enters the ridge

1. **The ridge is not in the core space.** It is fitted on, and predicts, log1p of training count tracks scaled to 10 million reads (`tools/t406/xcell_regress.py` lines 149 to 165 and 401). Each count track is the pileup of extended reads after that library's own deduplication, at that library's own fragment length (attribute `counting_rule` of the count files; probe `units.txt`). `tools/t434/fusion.py` `ridge_core` then divides by the target's fragment length and calls the result a core. Processing therefore enters three times: in the same-cell input features (the target cell's own libraries), in the regression targets (the five fit cells' libraries), and again when the model's rendering applies single-end deduplication to a core that was already deduplicated.
2. **The ridge's core is low.** Its mean should be 1. The ratio of the ridge's core mean to the model's core mean has a median of 0.85 on 85 single-end targets (range 0.42 to 1.38) and is 0.62, 0.52 and 0.99 on the three paired-end proxies (`tables/core_means.tsv`). Causes visible in the code: the regression is in log space and returns a geometric-type mean (stated in the module's own docstring), and the fragment-length conversion mixes libraries.
3. **H3K9ac in numbers** (pilot chromosomes, ridge refitted without the defective library; `scores/val_pilotnd/C25M26.diag.json`). Core mean: model 1.14, ridge 0.71, core-space ridge 0.83. Mean of the top 1% of bins: 10.9, 6.3, 7.4. In the model's 90th to 99th percentile band the ridge's core is 1.54 against 2.88; in the top 0.1% it is 12.7 against 21.9. The ridge is lower by a near-constant factor of about 0.55 above the median, and equal below it. Rendered track in the top 2% of official bins: the model reaches 0.89 of the official mean, the ridge 0.31, the plain blend 0.41. Correlation with the official track: model 0.752, ridge 0.768, plain blend 0.772. So the shape is fine and the height is lost.
4. **The earlier loss of correlation came from one defective library.** The H3K4me3 library of this cell type has reads on chr1 to chr4 only (`scan.tsv`: 18 of 22 autosomes empty; it is the only such track of 312). The stored ridge read it as its most informative input. With it, the ridge's correlation on H3K9ac was 0.672 and the plain blend's was 0.708 (pilot); without it, 0.768 and 0.772. This agrees with the design lead.
5. **Paired-end libraries sit in two cell types.** Of the 20 non-single-end pooled training libraries, 7 are in the cell type of the H3K9ac experiment and 6 in one other. For that experiment, 7 of 9 ridge inputs are mixed or paired-end libraries of 60 to 100 million reads, while its five regressors were fitted on cell types with single-end inputs.
6. **Run-type matching is not possible with this training set.** Training cell types with a non-single-end library of the target assay and a shared input: 0 for the DNase-seq and the H3K4me1 proxy, 1 for H3K9ac. With that one fit cell (and the defective library still present) the ridge's correlation was 0.50 against 0.67. Run type as a covariate cannot be identified, because each regressor has one target library.

## 5. Proposal

Place on the PI's scale: level 2 (an agnostic model plus a separate cross-cell step after prediction). Zero-shot use is unchanged.

1. **Refit every ridge without the defective H3K4me3 library** before any blend is registered. This is a correction, not a choice.
2. **Replace the plain blend by the mean-matched blend** as the candidate cross-cell step, with training-fitted shrinkage factors. Reason: it is the only tested form that did not lose to the plain blend on single-end targets and did not lose to the model alone on any paired-end proxy. It has no fitted parameter and reads nothing from the target experiment: it restores the defining property of a core (mean 1) that the ridge violates. What is lost: 0.024 of board value on sharp active marks at the recorded depth, and the mixed-run-type H3K4me2 experiment gets worse. The PI registers any change.
3. **Keep the shape-only blend as the conservative second look**, if the PI wants a form that cannot change heights. Its cost is about half of the blend's board gain, and it inherits the model's own height errors.
4. **Do not adopt the core-space ridge, the run-type-matched ridge, the top-1% rescale, or the low-signal-only blend.** The core-space ridge fixes the mechanism in part (core mean 0.83 against 0.71 on H3K9ac; best on three of four non-single-end experiments in correlation) but ties or loses on single-end targets. Its height gain is covered by the mean match at no cost.

## 6. Next steps, ranked, with cost

1. Genome-wide validation board of the mean-matched blend with refitted ridges, three-seed model, at both depths, next to the plain blend on the same code path. About 60 CPU-h (43 genome-wide ridge refits at 20 GB and scoring). It replaces the projection by a measured board.
2. Mean-matched blend with the core-space ridge (the two fixes together). The ridge refits exist for 35 validation experiments and all training libraries; scoring only, about 10 CPU-h.
3. A dedicated fold model that leaves out the 17 other non-single-end training libraries (4 ATAC-seq, 2 DNase-seq, 11 histone). About 110 CPU-h per seed for training plus about 20 CPU-h for ridges and scores. It would raise the paired-end proxy count from 3 to about 20 and would give the first ATAC-seq test. This is the step that turns "weak evidence" into a measurement.
4. Refit the ridges of the 15 affected left-out training libraries without the defective library, so that all 45 enter the control set. About 15 CPU-h.

## 7. Not determined

- No genome-wide score of any new form. The genome-wide job for the two experiments of the paired-end cell type ran out of memory and was not rerun.
- Paired-end evidence is 3 experiments of 3 assays in 3 cell types; no ATAC-seq; one seed for the two training proxies.
- 8 of 43 validation experiments lack the core-space ridge (two ridge tasks failed: one time limit, one memory limit). They are 5 sharp or other active marks, 2 broad active and 1 repressive. They take the plain blend in the board row of that form.
- The validation ridges of this lead were refitted on the pilot chromosomes for 11 experiments and are the stored genome-wide fits for 32.
- The recorded-depth scores of the left-out H3K4me1 training library use its stored ridge (which names the cell type of the defective library as a neighbor); its capped-depth scores use the refit. The two agree within 0.012 in correlation.
- Whether a 30 million tag cap is right for paired-end blind experiments (the diagnosis lead notes a different constant for the blind set).
- The core-space inverse of deduplication is approximate for pooled replicates (20 of 108 tracks reached its ceiling in one fit).

## Verification by a second route

- The correlation of every scored row was recomputed from plain moments and equals the frozen scorer's value to 2e-12 (727 rows).
- The stage-1 scores reproduce two independent earlier results: the blind-risk check on H3K9ac (model 0.752, plain blend 0.708 on the pilot chromosomes with the stored ridge) and the shrinkage lead's share scores on the two paired-end training libraries (0.623 and 0.776; 0.500 and 0.563).
- The headline (the mean-matched blend ties or beats the plain blend on single-end targets) holds on two disjoint sets and two models: 41 validation experiments under the three-seed model and 29 clean training libraries under the fold model, at both depths, in direct paired measures and in the projected board.

## Compute

Fir only. Reserved 85.5 CPU-h of the 90 CPU-h cap (the extra 20 CPU-h were not used); used about 45 CPU-h. Ledger: `JOBS.tsv`. No job is running. Files on Fir are only under `/scratch/mforooz/t434/leads/xcell-blendfix/`.

## TL;DR

The paired-end H3K9ac failure of the blend had two parts. The loss of correlation was one defective input library and disappears when the ridge is refitted without it. The loss of height is real: the ridge is not fitted in the processing-free core space and its core is too low (mean 0.62 to 0.85 of the model's, where both should be 1). Multiplying the ridge's core by one number so that its mean matches the model's, with no fitted parameter, keeps the full validation gain of the blend (projected board 0.233 against 0.256, and 0.241 against 0.255 at the capped depth; ties that lean better) and never lost to the model alone on the three paired-end proxies, where the plain blend lost twice. The shape-only blend is safe against the ridge's height but keeps only about half the gain and failed where the model's own height was wrong. The evidence for paired-end safety is three experiments and a projected board, so the next step is a genome-wide board of the mean-matched blend (about 60 CPU-h), and after that a fold model that leaves out the remaining paired-end training libraries (about 130 CPU-h).
