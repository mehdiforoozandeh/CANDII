# Source detection: can a classifier tell a converted ChIP-Atlas track from the ENCODE-processed track?

Written 2026-12-18. Paths are relative to `cruxvault/INSTRUCTIONS/Epi4D/conversion_check/`. The Fir work folder is `/scratch/mforooz/epi4d_srcdet/` (call this `S`). The recipe is the frozen recipe of `METHODS.md` section 3 (revision of 2026-12-18). Neither the recipe nor the pass rule was changed.

## 1. Question

Most Epi4D test measurements are converted ChIP-Atlas tracks, and most training measurements come from the other two sources. If the conversion leaves a systematic trace, a model can learn the source, and the train/test shift can confound the results. The test asks two things. First, can a classifier that never saw the experiment tell the converted track from the ENCODE-processed track of the same experiment? Second, if it can, which feature carries the trace, and how large is the trace next to ordinary variation between experiments?

Terms:
- Track 1 is the reference: the ENCODE filtered BAM, piled up with ENCODE's own fragment length. Track 2 is the same reads passed through ChIP-Atlas-style coverage and then the recipe. Track 3 is the real ChIP-Atlas bigWig through the recipe. Half 1 and half 2 are the reference reads split in two by read name.
- AUC is the area under the ROC curve, i.e. the probability that the classifier scores a random converted window above a random reference window. 0.5 means no separation.
- Leave-one-pair-out (LOPO) validation trains on all pairs except one and tests on the held-out pair. The classifier never sees the test experiment.
- A pair is a ChIP-Atlas experiment and its matched ENCODE reference.

## 2. Result

1. **The converted track carries a trace that generalizes across experiments, and the trace is mostly in paired-end data.** LOPO median AUC, track 3 against the depth-matched reference, window-normalized features: 0.555 on 2.5 kb windows and 0.622 on 25 kb windows. The half-against-half null gave 0.499 and 0.498. On paired-end pairs the AUC was 0.681 and 0.872. On single-end pairs it was 0.528 and 0.565 (table 4.1).
2. **The trace comes from the count-space conversion, not from the ChIP-Atlas pipeline.** Track 2 against the reference (same reads, conversion only) gave 0.551 and 0.604. Track 3 against track 2 (the ChIP-Atlas read set alone) gave 0.521 and 0.558.
3. **Depth is not the tell.** Track 3 against the full-depth reference gave the same AUC as against the reference thinned to the depth of track 3 (0.556 and 0.623).
4. **The trace is smaller than ordinary between-experiment variation.** Inside one pair (train on half of the chromosomes, test on the other half), track 3 against track 1 gave a median AUC of 0.759 (2.5 kb) and 0.931 (25 kb). Two ENCODE experiments of the same assay gave 0.968 and 1.000. Single-end against paired-end ENCODE references, a processing difference already present in the training data, gave 0.716 and 0.890 by LOPO.
5. **The features that carry the trace** (section 5): in paired-end data, the share of odd bin values rises from 0.478 to 0.536 (Cohen's d 2.0 per pair on 25 kb windows, 8 of 9 pairs) and the share of zero bins falls from 0.172 to 0.122 (d -0.61, 9 of 9 pairs). This is the signature of mate coupling: the reference piles up both mates of a fragment, so their boxes overlap and the counts move in steps of 2. The recipe places the two mates independently. In single-end data the trace is a small loss of autocorrelation at lag 7 bins, i.e. about one fragment length (0.206 to 0.156, d -0.20, 13 of 13 pairs).
6. **Whole tracks are separable.** With one feature vector per chromosome, the LOPO median AUC was 0.756 (paired-end 0.975, single-end 0.739). At this level the ChIP-Atlas read set alone (track 3 against track 2) also separates (0.773). The carrier is an excess of mass near the near-repeat mask (section 5.3).

## 3. Design

### 3.1 Pairs

The 27 pairs of `FRESH.md` and `FRESH2.md` (`results/srcdet_pairs.tsv`): 20 spent pairs and 7 pairs of the second fresh batch.
- Main set, 22 pairs: conventional ChIP-seq with a sound reference. 13 single-end and 9 paired-end; 6 broad marks, 8 narrow marks, 8 transcription factors (CTCF, POLR2A). Four use our own alignment of the FASTQ as the reference (ChIP-Atlas-only experiments of `HELDOUT_CAONLY.md`).
- Reported apart, never used for training: the 3 Mint-ChIP-seq pairs (SRX11167171, SRX11159914, SRX11167263), and 2 pairs whose reference is known to be wrong: SRX2156897 (the ENCODE BAM merges reads that ChIP-Atlas never had; `FRESH.md` section 4.1) and SRX7267241 (reference fragment length 50 bp).

### 3.2 Arrays

The per-pair arrays of the final recipe did not exist: every pair job deleted its npz after scoring. They were rebuilt on Fir with the command of `scripts/fresh2_pair.sbatch` unchanged (same options, so the same random seeds), by `scripts/srcdet_build.sbatch` (job array 11600012, 27 tasks, 26 to 44 min each). Only 5 tracks were kept: `ref`, `h1`, `h2`, `t2_localp1_assay`, `t3_localp1_assay`, the raw integer recipe output with no depth scaling. Check of the rebuild: for every pair, the read counts, the decoder spans of tracks 2 and 3, the recipe and reference fragment lengths, the mask class, and the per-chromosome decoder statistics of both tracks were equal to those of the scored runs (`S/out_reg/*.f2reg.json`, `epi4d_fresh2/out/*.fresh2.json`).

### 3.3 Depth-matched reference (a change to the design)

The mappable mass of the converted tracks differs from that of the reference: over the 22 main pairs, track 2 holds 0.82 to 1.09 and track 3 0.87 to 1.29 times the reference mass (the near-repeat mask removes reads; ChIP-Atlas holds more reads; the recipe d differs from the reference d). Shallower data has lower autocorrelation and more zero bins, so a depth difference can look like a trace. Per-window normalization removes the mean but not these effects. So I added a depth-matched reference: the reference reads thinned at read level (mates together, by a hash of the read name) to the mappable mass of track 3 (`refthin3`) or of track 2 (`refthin2`), then piled up by the rule of track 1. The thinned mass matched the target within 0.01%. Thinning cannot add reads: where the converted track is deeper than the reference (9 of 22 main pairs for track 3), the thinned reference is the full reference. The main comparison is track 3 against `refthin3`. The comparison with the full-depth reference is reported beside it.

### 3.4 Windows and strata

Code: `scripts/srcdet_features.py` (job array 11602025). Bins, the exclusion list, the low-mappability (lowmap) bins and the strata are those of `metrics.py`. Windows are a grid of 100 bins (2.5 kb) or 1,000 bins (25 kb). A window is eligible when it holds no excluded and no lowmap bin. Its stratum is peak if it holds a peak bin, else flank if it holds a flank bin, else background. Per pair and stratum, up to 1,500 windows (2.5 kb) or 400 (25 kb) were drawn (numpy seed 0). The same windows serve every track. The near-repeat mask enters as a window covariate (`nr`, the share of bins within 200 bp of a masked base), and AUC is also reported for the lowest and highest third of `nr`.

### 3.5 Features

Per window, x is the 100 or 1,000 bin values:
- logmean, log(1 + mean); fano, variance over mean (raw set only).
- cv2, variance over mean squared (normalized set only).
- zero, the share of zero bins; maxmean, maximum over mean.
- acf1 to acf10, the autocorrelation at lags of 1 to 10 bins.
- odd, the share of odd values among nonzero bins; flat, the share of adjacent bins with equal values. Both are integer-lattice signs.
- rough, the mean absolute step between adjacent bins over the mean.
- nearmask, the share of window mass within 200 bp of a near-repeat-masked base, minus the share of such bins.
- hw, log of the width of the run above half the maximum that holds the maximum (peak width at half height).

Feature sets: raw (depth features kept) and normalized (no logmean, no fano; cv2 in their place). The second classifier, on the raw window, is a spectral representation, i.e. the log periodogram of x / mean - 1 (50 frequencies, or 25 log-spaced bands for 25 kb) plus 10 quantiles of x / mean. A 1D convolutional model was not built: torch is not in the environment, and no new package was allowed.

Chromosome-level features (one vector per chromosome and track): logmean, fano over background bins, cv2, zero, acf1 to acf10, odd, flat, rough, nearmask, the mass shares in peak and flank bins, and the 99.9th percentile over the mean.

### 3.6 Classifiers and validation

Code: `scripts/srcdet_classify.py` (job 11602026). L2-regularized logistic regression by Newton steps, written in numpy (scikit-learn is not in the environment). Features are standardized on the training folds only. LOPO over the 22 main pairs; the 5 other pairs are scored by the model trained on all 22. AUC per held-out pair, then the median, by stratum, by layout and by assay class.

### 3.7 Controls

| control | label 1 | label 0 | what it measures |
|---|---|---|---|
| (a) | half 2 | half 1 | the null; expected AUC 0.5 |
| (b) | track 2 | reference thinned to track 2 | the count-space conversion alone |
| (c) | track 3 | track 2 | the ChIP-Atlas pipeline (read set) alone; same conversion on both sides |
| (d) | reference of experiment A | reference of experiment B, same assay | ordinary between-experiment variation (28 couples) |
| layout | paired-end reference | single-end reference | a processing difference that training data already holds |

Control (d) has no label that is consistent across experiments, so LOPO does not apply to it. For a scale that covers (d), every comparison was also run inside one pair, i.e. trained on windows of even-numbered chromosomes and tested on the others (`srcdet_within.tsv`). The within-pair AUC is an upper bound: it also learns what is special about that one experiment. The windows of (d) lie at different positions in the two experiments, and the two experiments differ in cell type, so (d) mixes laboratory and biology.

### 3.8 Second method

Two checks of the headline AUC. First, a different classifier, shrinkage linear discriminant analysis, on the same LOPO folds. Second, a label permutation: the two labels of each training window were swapped at random (3 repeats per setting).

## 4. Results

### 4.1 AUC table

LOPO median AUC over the 22 main pairs, logistic regression (`results/srcdet_auc_summary.tsv`, `results/srcdet_auc_lopo.tsv`). Each cell is raw / normalized features.

| comparison | 2.5 kb, all | peak | flank | background | 25 kb, all | peak | flank | background |
|---|---|---|---|---|---|---|---|---|
| main: track 3 vs depth-matched reference | 0.568 / 0.555 | 0.576 / 0.552 | 0.585 / 0.562 | 0.556 / 0.538 | 0.655 / 0.622 | 0.642 / 0.609 | 0.719 / 0.656 | 0.694 / 0.635 |
| track 3 vs full-depth reference | 0.568 / 0.556 | 0.573 / 0.552 | 0.583 / 0.561 | 0.555 / 0.539 | 0.655 / 0.623 | 0.638 / 0.613 | 0.714 / 0.656 | 0.696 / 0.643 |
| (a) half 2 vs half 1 | 0.499 / 0.499 | 0.498 / 0.500 | 0.498 / 0.500 | 0.496 / 0.493 | 0.497 / 0.498 | 0.496 / 0.498 | 0.491 / 0.496 | 0.499 / 0.499 |
| (b) track 2 vs reference (conversion only) | 0.561 / 0.551 | 0.573 / 0.557 | 0.578 / 0.560 | 0.552 / 0.533 | 0.648 / 0.604 | 0.666 / 0.598 | 0.763 / 0.641 | 0.679 / 0.620 |
| (c) track 3 vs track 2 (pipeline only) | 0.521 / 0.521 | 0.515 / 0.514 | 0.528 / 0.528 | 0.526 / 0.526 | 0.557 / 0.558 | 0.539 / 0.540 | 0.565 / 0.565 | 0.571 / 0.572 |

The spectral classifier gave 0.522 (2.5 kb) and 0.578 (25 kb) for the main comparison.

By layout, main comparison, normalized features: paired-end 0.681 (2.5 kb) and 0.872 (25 kb); single-end 0.528 and 0.565. Control (b) followed the same split (paired-end 0.682 and 0.889; single-end 0.520 and 0.559). Control (c) did not (paired-end 0.530 and 0.580; single-end 0.519 and 0.542).

By assay class, main, normalized: broad 0.555 and 0.608 (6 pairs); narrow 0.545 and 0.601 (8); transcription factor 0.596 and 0.687 (8). The transcription-factor pairs are mostly paired-end (6 of 8), so the class split mostly repeats the layout split.

By near-repeat covariate, main, normalized: lowest third 0.546 and 0.623, highest third 0.556 and 0.619. The trace does not sit near the mask.

Per pair, main, normalized, 25 kb (`srcdet_auc_lopo.tsv`): the 7 highest main pairs are paired-end, from 0.761 (SRX3322800, POLR2A) to 0.983 (SRX10976518, H3K27ac). The 9 paired-end main pairs range from 0.549 to 0.983; the 13 single-end main pairs from 0.406 to 0.735.

### 4.2 The scale: within-pair and between experiments

`results/srcdet_within.tsv`, median (minimum to maximum):

| comparison | 2.5 kb, raw | 2.5 kb, normalized | 25 kb, normalized |
|---|---|---|---|
| (a) half 2 vs half 1 | 0.502 | 0.503 (0.485 to 0.516) | 0.508 |
| (c) track 3 vs track 2 | 0.522 | 0.521 (0.498 to 0.593) | 0.563 |
| (b) track 2 vs reference | 0.775 | 0.755 (0.560 to 0.962) | 0.925 |
| main: track 3 vs reference | 0.780 | 0.759 (0.567 to 0.960) | 0.931 |
| (d) two experiments, same assay (28 couples) | 0.971 | 0.968 (0.733 to 1.000) | 1.000 |

Layout control (`results/srcdet_layout.tsv`): LOPO pooled AUC of paired-end against single-end references 0.706 (2.5 kb, raw), 0.716 (normalized), 0.891 and 0.890 (25 kb).

Inside one experiment, a classifier can learn its converted track. Across experiments, it learns only the part that is common to all, which is much smaller. Both the within-pair trace and the generalizing trace are smaller than the difference between two experiments of one assay. The generalizing trace of paired-end data (0.68 and 0.87) is of the same size as the single-end against paired-end difference of ENCODE references (0.72 and 0.89).

### 4.3 Track level

One feature vector per chromosome, 23 chromosomes per track, LOPO, normalized features (`results/srcdet_chrom_auc.tsv`): main median 0.756 (0.128 to 1.000), paired-end 0.975, single-end 0.739; (a) 0.496; (b) 0.875; (c) 0.773. Raw features: main 0.849. (Correction, 2026-12-19: the paired-end and single-end values here and in section 2 were quoted as 0.975 and 0.739; the medians of `results/srcdet_chrom_auc.tsv` over the 9 paired-end and 13 single-end main pairs are 0.9905 and 0.7146, which `MATEFIX.md` section 5 reports as 0.990 and 0.715.) So a classifier that sees a whole chromosome can tell most converted tracks. The pipeline-only control separates at this level too, through nearmask and the depth shares (section 5.3).

### 4.4 Pairs outside the main set

Scored by the model trained on the 22 main pairs (normalized, 2.5 kb / 25 kb): Mint-ChIP-seq SRX11167171 0.600 / 0.718, SRX11159914 0.610 / 0.795, SRX11167263 0.578 / 0.738, all paired-end and in the range of the conventional paired-end pairs. SRX2156897 (merged reference) 0.532 / 0.728. SRX7267241 (reference d of 50 bp) 0.005 / 0.006: the classifier separates it almost perfectly, in the reverse direction, because the wrong reference box is 4x too short. This shows that the test detects a fragment-length error of the reference.

### 4.5 Verification of the headline AUC

| setting | logistic regression | shrinkage LDA | label permutation, 3 repeats |
|---|---|---|---|
| 2.5 kb, raw | 0.568 | 0.548 | 0.490, 0.501, 0.463 |
| 2.5 kb, normalized | 0.555 | 0.539 | 0.494, 0.490, 0.473 |
| 25 kb, raw | 0.655 | 0.586 | 0.514, 0.501, 0.480 |
| 25 kb, normalized | 0.622 | 0.563 | 0.505, 0.489, 0.497 |

`results/srcdet_perm.tsv`; LDA rows in `srcdet_auc_summary.tsv`. The second classifier finds a smaller but nonzero trace. The permutation gives about 0.5.

## 5. The features that carry the trace

### 5.1 Importance

Leave-one-pair-out permutation importance, i.e. the drop in held-out AUC when one feature is shuffled, median over pairs (`results/srcdet_importance.tsv`). Normalized set, 2.5 kb: acf7 0.058, acf3 0.041, acf9 0.040, acf2 0.031, acf4 0.028, acf1 0.025. 25 kb: acf3 0.109, acf2 0.097, acf1 0.096, odd 0.074, acf7 0.065, acf4 0.064.

Ablations, LOPO median AUC, normalized (`srcdet_auc_summary.tsv`, sets `norm_noparity`, `norm_noacf`, `norm_shape`): all features 0.555 / 0.622; without odd and flat 0.551 / 0.614; without acf1 to acf10 0.528 / 0.557; only odd, flat and acf1 to acf10 0.544 / 0.617. The autocorrelation and the parity features carry nearly all of the trace, and they partly carry the same information.

### 5.2 Effect sizes

Per pair, Cohen's d of the window feature (label-1 track minus label-0 track, pooled standard deviation); median over pairs, then the number of pairs with a positive difference (`results/srcdet_effect.tsv`, `results/srcdet_effect_pairs.tsv`; figure `results/srcdet_topfeature.png`). 25 kb windows, all strata:

| feature | layout | reference mean | track 3 mean | Cohen's d, main | pairs up | d, (c) pipeline only | d, (a) null |
|---|---|---|---|---|---|---|---|
| odd | paired-end | 0.478 | 0.536 | 2.00 | 8 of 9 | -0.09 | 0.01 |
| zero | paired-end | 0.172 | 0.122 | -0.61 | 0 of 9 | -0.16 | -0.01 |
| acf2 | paired-end | 0.843 | 0.826 | -0.20 | 3 of 9 | -0.01 | -0.01 |
| acf7 | single-end | 0.314 | 0.281 | -0.20 | 0 of 13 | 0.00 | 0.00 |
| hw | single-end | 2.595 | 2.506 | -0.18 | 1 of 13 | 0.01 | 0.01 |
| rough | single-end | 0.198 | 0.199 | 0.15 | 11 of 13 | -0.03 | -0.01 |
| nearmask | single-end | -0.012 | -0.011 | -0.12 | 6 of 13 | 0.12 | -0.01 |
| nearmask | paired-end | -0.016 | -0.013 | 0.10 | 9 of 9 | 0.23 | 0.01 |

On 2.5 kb windows the same features move in the same directions with smaller d (paired-end odd 0.57, zero -0.35; single-end acf7 -0.16).

Interpretation (the mechanism was inferred from the features; it was not tested directly):
1. **Paired-end mate coupling.** The reference extends both mates of a fragment one by one (`METHODS.md` section 1). When the fragment is close to d, the two boxes nearly coincide, so the reference counts move in steps of 2: the odd share is below 0.5, and zero bins are more common. The recipe decodes the mates as independent reads and assigns each a strand by its own binomial draw, so the coupling is lost. Control (b), which uses the same reads, shows the same shift, so the shift is from the conversion.
2. **Single-end box placement.** A read placed on the wrong strand moves its box by about d - L. This lowers the autocorrelation near the fragment length (lag 7 bins, about 175 bp) and narrows peaks slightly (hw). The effect is small (d about -0.2) but has the same sign in every single-end pair.

### 5.3 The ChIP-Atlas read set

Control (c) is near the null for windows (0.521 and 0.558). Its one consistent signal is nearmask: track 3 holds more mass near the near-repeat mask than track 2, in 22 of 22 pairs (d 0.12 single-end, 0.23 paired-end). These are reads that ChIP-Atlas keeps without a mapping-quality filter and that land just outside the mask. Track 3 also holds slightly more depth in mappable bins (logmean, d about 0.03 to 0.13). At the whole-chromosome level these small, consistent shifts add up, and they give the chromosome-level AUC of 0.773 for (c).

## 6. Candidate corrections

The frozen recipe was not changed. Two candidates are reported with their measured or expected effect.

1. **Route every training track through the same conversion** (measured). The ENCODE and other BAM-derived tracks are built as track 2, i.e. ChIP-Atlas-style coverage and then the recipe, so that all sources share the count space. The residual is control (c): LOPO 0.521 and 0.558 in place of 0.555 and 0.622 (paired-end 0.530 and 0.580 in place of 0.681 and 0.872); within one pair 0.521 and 0.563 in place of 0.759 and 0.931. It removes the mate-coupling trace without a change to the recipe. Cost: one recipe pass per BAM track (about 4 to 5 min of CPU per track, `METHODS.md` section 10), and every source loses the same information (strand, mate coupling). It does not remove the read-set trace near the mask (section 5.3).
2. **A mate-aware decoder for paired-end data** (not built, effect not measured). Place each decoded plus read with a partner minus read at about l + d - L, so that the two boxes coincide as in the reference. It targets the odd and zero shift of section 5.2. It changes the frozen recipe, so it was only listed.

No candidate was found that a post-hoc transform of the output track could apply: the parity and the short-lag autocorrelation come from where boxes are placed, not from their values.

## 7. Decisions made in this task (for the log)

1. Rebuilt the arrays with the unchanged `fresh2_pair.sbatch` command, kept 5 tracks, and kept the npz files on Fir (61 GB in `S/npz`). Reason: the scored runs had deleted them.
2. Added a reference thinned at read level to the depth of track 3 (and of track 2) and made it the label-0 track of the main comparison and of (b). Reason: the mappable mass of the converted tracks is 0.82 to 1.29 times that of the reference, and depth changes the shape features.
3. Main set of 22 pairs; Mint-ChIP-seq (3) and the two known reference defects (SRX2156897, SRX7267241) scored by the trained model but never trained on. Reason: the question is about the conversion; a wrong reference adds a trace of its own.
4. Window stratum by the strongest stratum the window holds (peak, then flank, then background); windows with any lowmap or excluded bin dropped. Reason: lowmap bins hold 3.8x to 35x the reference mass in track 3 (`METHODS.md` section 9) and are masked in production; a window that holds one would be an easy tell.
5. Distance to the mask entered as a window covariate (AUC by thirds of `nr`) and as a track-dependent feature (`nearmask`), not as a classifier input. Reason: it is equal for both labels, so a linear classifier cannot use it.
6. The raw-window classifier is a periodogram and quantile representation, not a 1D convolutional model. Reason: no torch and no new package.
7. Control (d) and the full comparison set also run inside one pair with a chromosome split; added a layout control (single-end against paired-end references, LOPO). Reason: (d) has no label consistent across experiments.

## 8. What was not checked

- Whether the mate-aware decoder of section 6 removes the paired-end trace.
- The cause of the paired-end trace was inferred from the features (parity, zero share), not shown by a direct test, for example a reference built with one box per fragment.
- Whether the trace changes a model's results. A trained Epi4D model was not tested for source shortcuts; the AUC here is the upper limit of what a separate classifier finds.
- Control (d) between experiments of the same cell type: no two pairs share a cell type, so (d) mixes laboratory and biology.
- Controls (input DNA), ATAC-seq and DNase-seq, single-end reads of 100 bp or longer, and the "other mark" class (none among the pairs).
- Other window sizes, nonlinear interactions between features (for example gradient boosting), and features of more than 25 kb.
- The 4 ChIP-Atlas-only pairs use our own alignment as the reference, not an ENCODE BAM; they were not analyzed apart.

## 9. Scripts, tables, jobs, disk

Scripts (`scripts/`): `srcdet_build.sbatch` (rebuild, 5 tracks kept), `srcdet_features.py` and `srcdet_features.sbatch` (windows, features, depth-matched references), `srcdet_classify.py` and `srcdet_classify.sbatch` (LOPO, controls, importance, effect sizes, permutation, track level), `srcdet_plot.py` (figures, from the tables only).

Tables (`results/`): `srcdet_pairs.tsv`, `srcdet_auc_lopo.tsv`, `srcdet_auc_summary.tsv`, `srcdet_within.tsv`, `srcdet_layout.tsv`, `srcdet_chrom_auc.tsv`, `srcdet_importance.tsv`, `srcdet_effect.tsv`, `srcdet_effect_pairs.tsv` (13 features and 4 comparisons; the full table, 2.0 MB, is `S/results/srcdet_effect_pairs.tsv`), `srcdet_perm.tsv`. Figures: `results/srcdet_auc.png` (AUC per comparison with the controls), `results/srcdet_topfeature.png` (per-pair Cohen's d of the top features by layout).

Jobs (Fir, account def-maxwl): 11600012 (rebuild, 27 tasks, 30 CPUs and 120 GB each, 26 to 44 min), 11602025 (features, 27 tasks), 11602026 (classifiers), 11600501 and 11602021 (feature tests on an old array), 11616621 (interim classifier on 19 pairs, `S/results_interim`). All completed.

Disk (Fir): `S/npz` 61 GB (5 tracks per pair, kept for reuse), `S/feat` 302 MB. Nothing large came to the laptop.
