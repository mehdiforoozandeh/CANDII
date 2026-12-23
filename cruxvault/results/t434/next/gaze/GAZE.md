# Looking at the data: statistical properties of the EIC count dataset that miniCANDI can use

Task t434, 2026-12-21. Exploratory study. No model was trained and no blind data was read.

## What was studied

- **Tables:** `/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34` on Fir (2,816 rows). Rows with `in_eic = blind` were dropped at the table read, so no blind file was opened.
- **Experiments:** 367 pooled base views (the full-depth, default-processing count track of an experiment). They are 267 training tracks, 45 validation tracks and 55 input controls. Also 443 biological-replicate views (233 replicate pairs from `pairs.tsv`), both halves of the reads of each base view (pseudoreplicates, i.e. a random split of one experiment's reads), and 1,200 designed arms (the same reads processed another way).
- **Positions:** chr1, chr8 and chr21 from 10 Mb on, at 25 bp. That is 17,232,200 bins. 16,242,725 bins (94.3%) are valid. The other bins have no read in any training track (989,448 bins) or have a mean control signal over 20 times the uniform level (27 bins).
- **Transform:** `t = arcsinh(count / mean count of the experiment)`, that is, arcsinh of the fold over a uniform library. It stands in for the challenge's `arcsinh(-log10 p)`, which needs a control-based p-value track that most rows do not have. Every correlation and MSE below is in this transform unless it says "counts".
- **Fit and test:** every fitted predictor was fitted on chr1 and scored on chr8 + chr21.
- **Code:** `tools/t434/gaze/` (one module per stage; `figs.py` draws every figure from the small JSON results). Results: `/scratch/mforooz/t434/gaze/out/*.json` on Fir. All numbers quoted here are in `numbers.json` beside this file. Jobs: `JOBS.tsv` beside this file.

"How sure" uses three levels. High: a direct measurement on all experiments, with a large effect. Moderate: a direct measurement with a known caveat. Low: few experiments, or an indirect argument.

---

## Finding 1. The counts are low and sparse, and the sparsity is signal, not excess zeros

![marginals](fig01_marginals.png)

**Observation.** The median count per 25 bp bin is 1.6 for histone ChIP-seq and for controls, and 9.5 for DNase-seq.

| class | experiments | mean count | bins at zero | zeros under a Poisson with that mean | share of counts in the top 1% of bins | NB size from the marginal |
|---|---|---|---|---|---|---|
| narrow histone | 161 | 1.64 | 43% | 19% | 14% | 0.32 |
| broad histone | 110 | 1.91 | 34% | 15% | 8% | 0.91 |
| control | 55 | 1.64 | 29% | 19% | 4.5% | 3.6 |
| DNase-seq | 37 | 9.54 | 19% | 0.007% | 23% | 0.14 |
| ATAC-seq | 4 | 4.84 | 10% | 1% | 14% | 0.08 |

(NB size is the Negative Binomial parameter `n`: the variance is `mean + mean^2 / n`, so a small size means a wide spread.)

- The marginal distribution is far from Poisson. But between replicates the counts ARE Poisson at low counts (Finding 3). So the extra zeros and the small marginal NB size come from the rate changing along the genome. They are not zero inflation.
- The tails are heavy but finite. The Hill tail index (the power-law exponent of the top 0.1% of bins; smaller is heavier) is 4.3 (narrow), 5.5 (broad), 7.4 (control), 3.2 (DNase-seq) and 2.3 (ATAC-seq). The 99.99th percentile count is 71 for narrow histone and 350 for DNase-seq.
- Depth scaling: the mean count follows depth almost exactly (correlation of log mean with log depth 0.92 to 0.997 within a class). The zero fraction falls with depth (correlation -0.77). The share of counts in the top 1% of bins does not depend on depth (correlation -0.2 for histone marks). It is a property of the experiment's enrichment, not of its depth.
- Read length: a causal test is in Finding 9. Cutting 76 bp reads to 36 bp changes the track by 13% of the sampling noise. Read length is a minor covariate.

**How sure.** High. 367 experiments, direct counts.

**How the model could use this.**
- Keep depth as an exact multiplier on the predicted mean (an exposure offset, `mean = depth x shape`), not as a feature the network must learn to scale by.
- Do not add a zero-inflation head. The data does not need one.
- The top-1% share is a depth-free per-experiment "enrichment strength". It varies 3-fold within one assay. It is a natural scalar covariate for the output side (the model already has FRiP in its QC columns; this is the same idea measured without a peak caller).

---

## Finding 2. Sampling noise is shared between neighboring bins: each read is counted 5 to 9 times

![noise autocorrelation](fig02_noise_autocorrelation.png)

**Observation.** The difference between the two read halves of one experiment is pure sampling noise. Its correlation between adjacent bins is 0.82 to 0.87. It falls in a straight line to zero at 150 to 175 bp for histone marks, and near 300 bp for accessibility assays. The cause is the counting rule: a read is extended to the fragment length, so one read adds 1 to about 6 neighboring bins.

The variance of a window sum is therefore larger than Poisson by a constant factor, the "inflation": 5.4 (narrow histone), 6.3 (broad histone), 6.2 (control), 7.9 (DNase-seq), 9.0 (ATAC-seq). The inflation equals the fragment length divided by 25 bp (right panel).

**How sure.** High. Measured on all 367 experiments, and it agrees with the fragment length in the table.

**How the model could use this.**
- A likelihood that treats bins as independent counts every read 5 to 9 times. Its predictive intervals for any sum over bins are too narrow by a factor of 2.3 to 3 (the square root of the inflation). The per-bin dispersion head cannot repair this, because the error is in the independence assumption.
- The repo already has the fix: the read-start head (`tools/minicandi/read_start.py`), which predicts the reads that START in a bin and converts to overlap counts with a fixed kernel. In read-start space each read is counted once and neighboring bins are independent given the rate. This finding is the data argument for making it the default head.
- If the overlap-count head stays: divide the per-bin NB log-likelihood by the inflation of the target experiment (known from the fragment length covariate), and widen pooled intervals by its square root.

---

## Finding 3. Between replicates the noise is Poisson at low counts, and one NB size per assay class describes the rest

![replicate dispersion](fig03_replicate_dispersion.png)

**Observation.** For a pair of biological replicates, the split of a bin's total count between the two is binomial when both follow a Poisson with a shared rate. The measured variance of the split, over the binomial variance, is 1.00 to 1.07 for totals of 1 to 2 and 1.25 at a total of 6. It rises with the count.

- Histone marks: the implied NB size is close to constant, 8 to 13, over mean counts from 2 to 76 per replicate (233 pairs). A constant size is the standard NB law, variance = mean + mean^2 / size.
- At the median histone count of 1.6 the extra variance is 1.6^2 / 10 = 0.26 against a Poisson variance of 1.6. The NB term matters only in the top few percent of bins (count over about 10).
- DNase-seq: the size rises from 8 to about 80 as the count grows. DNase-seq peaks are closer to Poisson than histone peaks.
- Controls: size 20 to 70. Controls are nearly Poisson.
- At 1 kb the variance between replicates is 7.4 (narrow), 7.5 (broad), 9.0 (control) and 9.2 (DNase-seq) times Poisson. Read sharing alone (Finding 2) gives 5.4, 6.3, 6.2 and 7.9. So the true extra-Poisson factor at 1 kb is only 1.2 to 1.45.

**How sure.** Moderate. The test is exact under the Poisson null. The caveat: replicates of unequal quality (one with weaker enrichment) add to the measured spread, so the true biological size is 10 or larger.

**How the model could use this.**
- The irreducible noise needs very few parameters: one NB size per assay class, about 10 for histone marks, larger for DNase-seq and controls. A free per-bin size `n` has almost nothing to learn from the data noise.
- What a per-bin `n` does learn in training is the model's own error in the mean. Make this split explicit: `1/n = 1/n_assay + u(bin)`, with `n_assay` a learned scalar per assay (start it at 10) and `u >= 0` a small head for the model's uncertainty. This is a change in `tools/minicandi/mm_head.py`. It gives calibrated intervals with a head that cannot hide a bad mean behind a small size.

---

## Finding 4. The noise ceiling: a perfect model reaches a Pearson of 0.6 to 0.9 at 25 bp

![noise ceiling](fig04_noise_ceiling.png)

**Observation.** The Pearson correlation between the two read halves, at 25 bp, is 0.50 (narrow histone), 0.41 (broad histone), 0.21 (control) and 0.73 (DNase-seq). The ceiling for a perfect model scored against the full-depth track is `sqrt(2r / (1 + r))`:

| class | ceiling Pearson, 25 bp | MSE floor | track variance | share of the track that is noise |
|---|---|---|---|---|
| narrow histone | 0.82 | 0.14 | 0.48 | 29% |
| broad histone | 0.76 | 0.14 | 0.44 | 32% |
| control | 0.59 | 0.21 | 0.37 | 57% |
| DNase-seq | 0.92 | 0.04 | 0.35 | 11% |

- By assay the ceiling runs from 0.67 (H3K9me3) and 0.72 (H3K27me3) to 0.86 (H3K4me2, H3K79me2), 0.87 (H3K4me1) and 0.92 (DNase-seq).
- The noise leaves quickly with scale. Half-against-half Pearson is 0.82 (narrow), 0.78 (broad), 0.52 (control), 0.93 (DNase-seq) at 1 kb and 0.97, 0.96, 0.87, 0.99 at 10 kb.
- Biological replicates agree at 0.48 (narrow), 0.45 (broad), 0.64 (DNase-seq) and 0.28 (control) at 25 bp, and at 0.79, 0.75, 0.89 and 0.57 at 1 kb.
- Depth sets the ceiling: after the assay is known, depth explains 40% of what is left of the half-against-half Pearson.

**How sure.** High for the ordering and the sizes. Moderate for the exact values, because the transform is a stand-in for the challenge's and the ceiling counts sampling noise only.

**How the model could use this.**
- About 30% of a histone target at 25 bp is noise. A score against it has a hard upper limit. Report each model score as a share of the track's own ceiling. This turns "0.55 on H3K9me3" and "0.75 on DNase-seq" into comparable numbers.
- The targets are clean at 1 kb. A loss on counts summed over 200 bp and 1 kb blocks gives the mean a much less noisy training signal. The repo has this as `tools/t434/coarse_loss.py`. The data supports a real weight on it (see also Findings 7 and 8).
- Inputs carry the same noise. Finding 7 shows how to use them.

---

## Finding 5. Across cell types a few directions are enough, and neighbor cells add nothing beyond them

![cross-cell rank](fig05_cross_cell_rank.png)

**Observation.** For one assay, take the matrix of cells by positions.

- The mean over cells explains 25% (H3K9me3) to 45% (DNase-seq) of the variance at 25 bp, and 39% to 58% at 1 kb. The median is about 35% and 55%.
- The cell-specific rest has no sharp low-rank cut. Its effective rank (the number of directions that carry the variance, by the participation ratio) is 12 of 34 cells for DNase-seq and 13 of 30 for H3K4me3. The first direction holds 12% to 29%. Much of this spread is noise, which has full rank.
- For prediction the picture is simpler. Each training track was left out and predicted from the other cells' tracks of the same assay (median Pearson at 25 bp, on chr8 + chr21):

| predictor | DNase-seq | H3K4me3 | H3K27ac | H3K36me3 | H3K9me3 |
|---|---|---|---|---|---|
| single most similar cell (oracle choice) | 0.59 | 0.45 | 0.49 | 0.48 | 0.32 |
| mean of all other cells | 0.63 | 0.54 | 0.51 | 0.55 | 0.39 |
| mean of the 5 most similar cells (oracle choice) | 0.66 | 0.56 | 0.52 | 0.56 | 0.44 |
| mean + 3 principal directions | 0.67 | 0.58 | 0.55 | 0.57 | 0.49 |
| best linear mix of all other cells | 0.70 | 0.60 | 0.58 | 0.59 | 0.50 |
| noise ceiling | 0.91 | 0.78 | 0.83 | 0.77 | 0.70 |

- One neighbor cell is worse than the mean of all cells, because one track carries its own noise. Five neighbors, even chosen with knowledge of the target, are no better than the mean plus 3 directions.
- Outlier cells: C25 and C31 are far below the other cells in every assay they have (median robust z-score -3.4 and -3.5 for "agreement with the cross-cell mean over ceiling", 8 and 6 assays). C02 is next (-1.2). All three come from one lab (Bernstein). For these cells the cross-cell mean reaches a Pearson of 0.13 to 0.39 where the ceiling is 0.74 to 0.92.

**How sure.** High that low rank suffices for a linear predictor (11 assays, 267 left-out tracks). Moderate for "neighbors add nothing": a nonlinear use of neighbors was not tested here.

**How the model could use this.**
- Replace the "5 neighbor cells" input by a learned cell code of 4 to 8 numbers per cell that mixes a small per-assay basis (the mean track plus a few direction tracks). It needs one forward pass and no neighbor lookup, and by this test it loses nothing against using every other cell.
- For the cell code to exist for a new cell, it must be computed from that cell's observed assays (an encoder over the cell's available tracks, pooled over the genome). Finding 11 tests whether the cell's other assays identify the right neighbors.
- The outlier cells need the same-cell assays (Finding 7); the cross-cell route fails for them.

---

## Finding 6. The same-assay baseline stops at about 65% of the ceiling, and its error sits in the top 20% of bins

![baseline gap](fig06_baseline_gap.png)

**Observation.**
- Over all left-out training tracks the cross-cell mean has a median Pearson of 0.52 at 25 bp against a median ceiling of 0.82. For the 45 validation tracks it is 0.54 against 0.81. The best linear mix of other cells adds 0.02 to 0.07.
- No assay is near its ceiling. The closest are the minor acetylation marks (H2AK5ac 0.71 against 0.89, H3K14ac 0.68 against 0.86, H3K18ac 0.66 against 0.91) and DNase-seq (0.63 against 0.91). The farthest are H3K9me3 (0.39 against 0.70), H2AFZ (0.40 against 0.81), H3K79me2 (0.42 against 0.86) and H3K4me1 (0.49 against 0.85).
- Where the error is (bins grouped by the target's own signal): 46% of the squared error is in the bottom 80% of bins, 28% in the 80 to 95% band, 17% in the 95 to 99% band and 7% in the top 1%.
- In the bottom 80% the error per bin (0.12 to 0.24) is at the sampling-noise floor (0.14). Nothing can be gained there. In the top 1% the error per bin is 10 to 15 times larger (H3K27ac: 2.5 against 0.17).
- The mean is biased toward the middle: it is 1.4 transform units too low in the top 1% of bins (about 4 times too low in counts) and 0.24 too high in the background.

**How sure.** High.

**How the model could use this.**
- All the gain a model can make over the cross-cell mean is in the top 20% of bins. Sample training windows toward them (the dataset's `train_regions` interface takes a sample weight per region) or weight the loss by the cross-cell mean signal.
- The shrinkage bias is the thing to beat: a model that only sharpens the cross-cell mean (higher peaks, lower background) already gains. A loss in count space (NB) rewards this; an MSE in a compressed transform does not.

---

## Finding 7. Other assays of the same cell carry mostly coarse-scale information

![cross-assay](fig07_cross_assay.png)

**Observation.** Correlation between two assays of one cell (median over the 20 cells with the most assays):

| pair | 25 bp | 1 kb | 10 kb |
|---|---|---|---|
| H3K27ac x H3K4me1 | 0.49 | 0.73 | 0.86 |
| H3K4me3 x H3K4me2 | 0.52 | 0.78 | 0.89 |
| DNase-seq x H3K27ac | 0.47 | 0.70 | 0.80 |
| H3K36me3 x H3K79me2 | 0.53 | 0.68 | 0.73 |
| H3K4me3 x control | 0.26 | 0.45 | 0.54 |
| H3K27me3 x H3K9me3 | 0.17 | 0.27 | 0.33 |
| H3K36me3 x H3K27me3 | 0.10 | 0.15 | 0.10 |

- Each assay predicted from all other assays of its cell, linear, same position: Pearson 0.36 (H3K9me3) to 0.73 (H3K4me2) at 25 bp, 0.52 to 0.91 at 1 kb, and 0.70 to 0.97 at 10 kb.
- H3K9me3 is nearly independent of every other assay (correlation 0.25 or less at 25 bp). H3K27me3 is next. These two also have the lowest ceilings.
- The control correlates with every ChIP assay: 0.2 to 0.3 at 25 bp and 0.4 to 0.6 at 10 kb. The background is shared, and it is a coarse-scale effect.
- The correlations at 25 bp are low mainly because both tracks are noisy there (Finding 4), not because the biology differs at fine scale.

![spatial structure](fig08_spatial_structure.png)

- Assay pairs stay correlated over distance (left panel above): DNase-seq x H3K27ac is 0.47 at the same bin, 0.27 at 1 kb and 0.13 at 10 kb.

**How sure.** High for the correlations (20 cells). Moderate for the reading "noise, not biology", which rests on the ceiling of Finding 4.

**How the model could use this.**
- Feed each input assay at several scales: the raw 25 bp counts and the counts summed over 200 bp, 1 kb and 5 kb, as extra input channels. The pooled copies are clean, and they hold most of the cross-assay information. A convolutional encoder can learn this pooling, but it must first average out noise that pooling removes for free.
- The receptive field must cover 10 kb at least.
- H3K9me3 and H3K27me3 get little from the other assays. For them the cross-cell route (Finding 5) and long-range context (Finding 8) are the main sources. Expect the lowest scores there, and judge them against their lower ceilings.
- Give the control to the model at coarse scale (1 kb or more). At 25 bp it is 57% noise.

---

## Finding 8. The signal is smooth over 100 bp and has structure out to 100 kb

(Middle and right panels of the figure above.)

**Observation.** The autocorrelation of the signal with the noise removed (computed between the two read halves, whose noise is independent):

| assay | distance where it falls to 0.5 | at 1 kb | at 10 kb | at 100 kb |
|---|---|---|---|---|
| control | 0.4 kb | 0.42 | 0.28 | 0.21 |
| DNase-seq | 0.7 kb | 0.43 | 0.23 | 0.17 |
| H2AFZ | 0.7 kb | 0.46 | 0.25 | 0.16 |
| H3K4me3 | 1.2 kb | 0.57 | 0.14 | 0.08 |
| H3K27ac | 2.4 kb | 0.68 | 0.32 | 0.18 |
| H3K4me1 | 3.1 kb | 0.67 | 0.37 | 0.21 |
| H3K27me3 | 4.6 kb | 0.62 | 0.45 | 0.26 |
| H4K20me1 | 10 kb | 0.65 | 0.50 | 0.28 |
| H3K36me3 | 16 kb | 0.74 | 0.55 | 0.26 |
| H3K79me2 | 16 kb | 0.81 | 0.58 | 0.21 |

- At 200 bp the noise-free autocorrelation is 0.69 to 0.90. The raw one is 0.36 to 0.65. Noise hides how smooth the signal is.
- At one or two bins the noise-free autocorrelation is 0.96 to 0.99. A 25 bp bin holds almost no signal that its neighbors do not hold.
- Every assay keeps an autocorrelation of 0.1 to 0.3 at 100 kb: a slow component (domains, copy number, mappability) lies under the peaks.
- Width of enriched runs (a run is a stretch of bins over a Poisson threshold): half of the enriched reads lie in runs wider than 2.0 kb for H3K4me3, 1.7 kb for H3K27ac, 1.0 kb for DNase-seq, 3.5 kb for H3K79me2, and only 0.5 kb for H3K36me3 and 0.2 kb for H3K9me3. The broad marks are weak per bin, so a bin-wise threshold breaks their domains into pieces. Their enrichment is visible only after pooling.

**How sure.** High.

**How the model could use this.**
- Predict the rate on a coarse grid and refine: a head at 200 bp plus a 25 bp residual head (a multi-scale decoder). For the broad marks the coarse head carries nearly everything.
- A smoothness prior on the predicted log-rate between adjacent bins is justified by the data (0.96 to 0.99 at 25 to 50 bp).
- Context: 30 kb or more for H3K36me3, H3K79me2 and H4K20me1. The slow 100 kb component can come from a very coarse input (10 kb pooled counts of all input assays and the control) at low cost.

---

## Finding 9. Covariates: depth dominates; processing knobs are small; the lab changes the shape of a track

![covariates](fig09_covariates.png)

**Observation (a), causal: the same reads processed another way.** MSE against the base view, to be compared with the sampling-noise floor of 0.13 (ranges are over assay classes):

| change | views | Pearson with the base view | MSE | reading |
|---|---|---|---|---|
| reads cut to 50 bp | 34 | 0.98 to 0.99 | 0.008 | negligible |
| duplicates kept | 364 | 0.99 | 0.002 to 0.007 | negligible, except at accessibility peaks |
| reads cut to 36 bp | 37 | 0.97 to 0.98 | 0.009 to 0.019 | small |
| read 1 only (paired-end data) | 42 | 0.88 to 0.96 | 0.025 to 0.077 | small |
| no mapping-quality filter | 359 | 0.81 to 0.89 | 0.07 to 0.12 | as large as the noise floor |
| 1/8 of the reads | 364 | 0.41 to 0.71 | 0.24 to 0.85 | dominant |

- Keeping duplicates matters only at accessibility peaks: the top 1% of bins gain 1.5 times the counts in DNase-seq and 1.7 times in ATAC-seq, against 1.07 elsewhere. The variance-to-mean ratio of DNase-seq goes from 41 to 231. For histone marks the gain is 1.18 at peaks and 1.07 elsewhere.
- Removing the mapping-quality filter adds 24% counts outside peaks and 3% in peaks: multi-mapped reads fill the background.

**Observation (b), across experiments.** After the assay is known (the assay explains 16% to 31% of each statistic), the share of the remaining variance explained by one more covariate (adjusted R^2):

| statistic of a track | depth | lab | read length | run type | fragment length |
|---|---|---|---|---|---|
| zero fraction | 57% | 28% | 15% | 10% | 0% |
| half-against-half Pearson | 40% | 17% | 6% | 6% | 2% |
| share of counts in the top 1% of bins | 2% | 15% | 10% | 0% | 1% |
| autocorrelation at 1 kb | 0% | 34% | 14% | 4% | 0% |
| agreement with the cross-cell mean | 4% | 11% | 15% | 6% | 0% |

**Observation (c).** The first principal direction of the cell x position matrix follows the lab. The share of its cell scores explained by the lab is 89% for H3K9me3, 55% for H3K4me3, 50% for H3K36me3 and H3K27me3, 47% for H3K4me1 and 43% for H3K9ac (6% for H3K27ac; DNase-seq has one lab). Depth explains under 1% to 23% of the same scores.

**How sure.** High for (a): a designed comparison on the same reads. Moderate for (b) and (c): the lab is confounded with the cell types the lab chose, so "lab" here is lab plus its biology.

**How the model could use this.**
- Depth is the one covariate that must be exact (Finding 1). Read length, run type and duplicate removal change a track by less than its sampling noise; they need little capacity.
- Duplicate removal acts only at high counts in accessibility assays. It is a saturation of the count, which the repo's recipe already renders in closed form (`tools/t434/recipe.py`, "dedup"). The data agrees with handling it as a fixed function, not a learned one.
- The mapping-quality filter is a background effect. A model could learn it as an additive background term tied to mappability.
- The lab changes the shape of a track (autocorrelation, concentration), not only its scale. The conditioning on the lab must therefore reach inside the network: FiLM in the trunk (`film_placement`, `tools/minicandi/trunk_film.py`), not only at the two ends. A check that costs one evaluation: score validation tracks with the lab covariate scrambled. If the score does not move, the model is ignoring a covariate that the data says matters.

---

## Finding 10. The 45 validation tracks are inside the training distribution

![validation against training](fig10_validation_vs_training.png)

**Observation.**
- Covariates: every lab, run type and processing layer of a validation track occurs in training for the same assay, with two exceptions: 1 track has a lab not seen for its assay, and 4 tracks have a read length not seen for their assay (each is seen for other assays).
- Signal statistics, as z-scores against the training tracks of the same assay (medians): depth +0.04, zero fraction -0.22, top-1% share -0.40, half-against-half Pearson +0.30, agreement with the cross-cell mean +0.53. The share of tracks beyond 2 standard deviations is 9% to 18%, against 5% expected.
- The validation tracks are slightly easier than a left-out training track: cross-cell mean 0.54 against 0.52, with the same ceiling (0.81 against 0.82).
- They cover 22 assays and 26 cells. Two validation tracks are in the outlier cell C25 (H3K9ac, H3K4me2), where the cross-cell mean reaches only 0.25 and 0.39.

**How sure.** High for covariates. Moderate for the statistics (3 validation tracks per assay at most).

**How the model could use this.** No change for distribution shift is needed. Validation is a fair, slightly optimistic stand-in for a left-out training track. Watch the two C25 tracks: they test the same-cell route alone.

---

## Finding 11. A linear ladder toward the ceiling

![linear ladder](fig11_linear_ladder.png)

**Observation.** Each of the 45 validation tracks, and every third training track left out (82 tracks), was predicted at 25 bp by least squares from training tracks only. The steps add feature groups. Median Pearson on chr8 + chr21:

| predictor | validation (45) | left-out training (82) |
|---|---|---|
| mean of the other cells, same assay | 0.535 | 0.530 |
| mean of the 5 nearest cells, found from the cell's other assays | 0.534 | 0.512 |
| mean of the 5 nearest cells, found with the target itself (oracle) | 0.535 | 0.540 |
| mean + 5 principal directions of the other cells | 0.579 | 0.572 |
| the cell's other assays alone (same position) | 0.640 | 0.514 |
| both | 0.702 | 0.640 |
| + the cross-cell means of those other assays | 0.706 | 0.646 |
| + copies of every input smoothed over 125 bp and 1 kb | 0.728 | 0.675 |
| + products of the cross-cell mean and each same-cell assay (a gate) | 0.732 | 0.682 |
| noise ceiling | 0.809 | 0.816 |

- A linear model with about 200 features reaches 90% of the noise ceiling on the validation tracks (0.728 of 0.809) and 83% on left-out training tracks.
- The share of the ceiling reached grows with the number of other assays measured in the cell: 0.81 with 1 to 3 assays (27 tracks), 0.85 with 4 to 9 (40 tracks), 0.93 with 10 or more (60 tracks).
- The two sources add. Same assay in other cells: 0.58. Other assays in the same cell: 0.64 (validation). Together: 0.70. Neither replaces the other.
- Nearest cells do not help. Five neighbors found from the cell's other assays score the same as the plain mean, or lower. Even the oracle choice gains nothing. The 5 neighbors found from other assays share 3 to 4 cells with the oracle 5, so the search works; the neighbors are simply not better than the mean.
- Smoothed copies of the inputs add 0.026 to 0.029. For the same-cell assays alone the gain is larger: 0.640 to 0.682 on validation. Smoothing removes the input noise of Finding 4.
- The gate products add 0.004 to 0.007. The reason: arcsinh is close to a logarithm at high counts, so a product of rates is already a sum in this space. The gating of Finding 12 is real, and a model that works in log-rate space already has it.
- By assay (all tracks; full ladder without the gate, against the ceiling): DNase-seq 0.73 of 0.90, H3K4me3 0.64 of 0.75, H3K27ac 0.59 of 0.67, H3K4me1 0.71 of 0.88, H3K9ac 0.66 of 0.77, H3K4me2 0.79 of 0.88, H3K36me3 0.70 of 0.83, H3K27me3 0.55 of 0.73, H3K9me3 0.58 of 0.73.
- For DNase-seq, H3K36me3, H3K27me3 and H3K9me3 the cell's other assays add 0.00 to 0.03 over the cross-cell part. For H3K9ac, H3K4me2, H2AFZ, H3K79me2 and H4K20me1 the cell's other assays are the stronger source.
- What is left. MSE of the full ladder on validation: 0.175 against a floor of 0.136. Outside the top 1% of bins it is 0.17, near the floor. In the top 1% of bins it is 0.51 against a floor of 0.05, and the prediction is still 0.6 transform units too low there (1.2 for the plain mean).

**How sure.** High for the ladder itself (127 tracks, held-out chromosomes, training inputs only). Moderate for "what is left", since the floor counts sampling noise only.

**How the model could use this.**
- The ladder is a baseline that any network must beat, and it is cheap: about 5 CPU-minutes for all 127 tracks. A network that scores below 0.73 on validation (in this transform) is not yet using what a linear model uses.
- The remaining gap is small in the background and large at peaks. So the network's job is peak height and peak shape in the top few percent of bins. Capacity and loss weight should go there (Finding 6).
- The network can start from the ladder: feed the cross-cell mean and directions as input channels (the "Average" channel is the first of these) and let the network predict a correction.
- Drop the nearest-cell search. Keep the cell's other assays, at several scales.

---

## Finding 12. Few enriched sites are shared by all cells, and the cell's own DNase-seq decides which shared sites are on

![enriched window sharing](fig12_enriched_window_sharing.png)

**Observation.** A 200 bp window is "enriched" in an experiment when it is in that experiment's top 5% by count. Training tracks only.

- Only 6% to 12% of a cell's enriched windows are enriched in over 90% of the other cells (H3K36me3 6%, H3K27ac 7%, DNase-seq 11%, H3K4me3 12%). For H3K4me1, H3K27me3 and H3K9me3 it is 1% or less.
- 7% (DNase-seq) to 24% (H3K9me3) of a cell's enriched windows are enriched in no other cell, among the assays with 16 or more cells.
- The probability that a window is enriched in a cell rises smoothly with the share of other cells enriched there, from 0.01 to 0.95. The other cells give a graded prior, not a yes or no.
- For active marks the cell's own DNase-seq splits that prior. At windows enriched in 25% to 50% of the other cells:

| assay | P(enriched), own DNase-seq enriched | P(enriched), own DNase-seq not enriched | cells |
|---|---|---|---|
| H3K4me2 | 0.56 | 0.11 | 5 |
| H3K27ac | 0.52 | 0.23 | 11 |
| H3K4me3 | 0.53 | 0.26 | 16 |
| H3K4me1 | 0.51 | 0.24 | 8 |
| H3K36me3 | 0.37 | 0.32 | 11 |
| H3K9me3 | 0.26 | 0.28 | 9 |
| H3K27me3 | 0.23 | 0.25 | 8 |

- For H3K36me3, H3K27me3 and H3K9me3 the cell's DNase-seq carries no such information.

**How sure.** Moderate. The effect is large and consistent over assays, but the top-5% quota is a crude definition of "enriched", least suited to broad marks.

**How the model could use this.**
- The two sources combine as a product of rates: a cross-cell prior that is switched on or off by a same-cell assay. In log-rate space a product is a sum, and Finding 11 confirms it: explicit product features add only 0.004 to 0.007 Pearson to the linear ladder. So the model needs no special gate, provided the cross-cell prior and the cell's own assays meet in log-rate space (log or arcsinh inputs, a log link on the output). Check that the cross-cell channel enters the network in that form.
- For the repressive and broad marks the gate must come from another source. The data shows none among the active marks. Their own long-range context (Finding 8) and the cell code (Finding 5) are what is left.

---

## The 5 most promising model changes, ranked

Ranked by the size of the measured effect and by how directly the data supports the change.

1. **Feed every input at several scales, and train with a coarse-scale loss.** Add the input counts summed over 200 bp, 1 kb and 5 kb as extra channels, and put real weight on the NB loss of 200 bp and 1 kb block sums (`tools/t434/coarse_loss.py`). Evidence: 30% of a histone track at 25 bp is noise and the noise is gone by 1 kb (Finding 4); cross-assay information is mostly at 1 kb and above (Finding 7); the signal is smooth over 100 bp (Finding 8); smoothed inputs add 0.03 to 0.04 Pearson even to a linear model (Finding 11).
2. **Replace the nearest-cell input with a low-rank cell code over a per-assay basis.** Give the model, per assay, the cross-cell mean and 3 to 5 direction tracks, mixed by a learned cell code of 4 to 8 numbers. Evidence: the mean plus 3 directions matches the best mix of all cells (Finding 5); 5 nearest cells score no better than the plain mean, with either way of finding them (Finding 11). This removes the neighbor lookup at no loss, and the directions add 0.04 Pearson over the mean.
3. **Spend the model on the top 20% of bins.** Sample or weight training windows toward bins where the cross-cell mean is high, and score peaks separately. Evidence: in the bottom 80% of bins every predictor is at the noise floor; after the full linear ladder the top 1% of bins still has 10 times the floor error and peaks are 0.6 units too low (Findings 6 and 11).
4. **Count each read once in the likelihood, and split the dispersion.** Make the read-start head (`tools/minicandi/read_start.py`) the default, or divide the per-bin log-likelihood by fragment length / 25. Write the NB size as a per-assay constant (about 10 for histone marks) plus a small per-bin term for the model's own uncertainty. Evidence: each read is counted 5 to 9 times (Finding 2); between replicates the noise is Poisson at low counts with a constant size near 10 (Finding 3). This mainly improves calibration (the q79 question), less the mean.
5. **Treat covariates by their measured size.** Depth is an exact multiplier on the mean. Read length, run type and duplicate removal change a track by less than its noise and need little capacity; duplicate removal stays a closed-form saturation. The lab changes the shape of a track and must condition the trunk, not only the ends; test it with a lab-scramble evaluation. Evidence: Findings 1 and 9.

Three things the data says NOT to build: a zero-inflation head (Finding 1 and 3), a nearest-cell search (Findings 5 and 11), and an explicit multiplicative gate between the cross-cell prior and the cell's own assays if the model already works in log-rate space (Findings 11 and 12).

---

## Decisions made for this study (the brief left them open)

| decision | options | choice and reason |
|---|---|---|
| chr21 start | bin 200,000; bin 400,000; bin 560,000 | bin 400,000 (10 Mb). The first nonzero bin is 201,268, and only 6.6% of the first 560,000 bins are nonzero. 10 Mb drops the dead prefix for any window length up to 50 kb. |
| valid bins | all bins; a mappability file; data-driven | data-driven: covered in at least one training track, and mean control signal at most 20 times uniform. It needs no extra file and it removes 5.7% of bins. |
| transform | counts; log1p; arcsinh of fold over uniform | arcsinh of fold over uniform. It is depth-free and is the closest stand-in for the challenge's arcsinh(-log10 p), which cannot be built for most rows (123 of 2,816 have a signal track). |
| one track per (cell, assay) | all rows; uniform layer first | uniform layer first, so that a track counts once. |
| noise ceiling | biological replicates; read halves | read halves for the ceiling (available for all 367 base views, and it is the ceiling against the pooled track that is scored); biological replicates reported beside it. |
| "enriched" | a peak caller; a Poisson threshold; a top-5% quota | Poisson threshold for widths (Finding 8); top-5% quota for sharing (Finding 12), because a quota does not change with depth. |
| ladder targets | all tracks; a sample | all 45 validation tracks and every third training track, to stay far below the compute cap. |
| ladder fit | all bins; a subsample | every 4th valid bin of chr1 to fit, every 2nd of chr8 + chr21 to score; 2.4 and 3.6 million bins are far more than the 200 features need. |
| compute | up to 300 CPU-h | 7 CPU-h used of the 300 CPU-h cap (10 jobs, 150 CPU-h reserved at the gate). The cache of counts took 5.6 minutes on 12 CPUs; every later stage ran in 1 to 6 minutes from that cache. One pending job of mine was cancelled and resubmitted smaller when the queue stalled. |

## Limits

- Three chromosomes only (PI rule for exploration). chr1 and chr8 are typical; chr21 is small and gene-poor.
- The transform is a stand-in. Ceilings and gaps in the challenge's own transform will differ in value; the ordering should hold.
- Every predictor here is linear in the transform. "A linear model cannot do X" does not show that the network needs a new part for X, only that X is where a nonlinear model can gain.
- The lab is confounded with the cell types each lab profiled.
- Validation tracks were used as targets and for statistics. No blind row was read.
