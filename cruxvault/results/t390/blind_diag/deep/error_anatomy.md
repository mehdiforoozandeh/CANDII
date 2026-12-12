# Error anatomy of the scored blind p-value tracks (issue 72, deep diagnosis)

2026-12-02. Question: why is miniCANDI's genome-wide Spearman rank near the top on the blind board while its Pearson and MSE ranks are poor?

## Method

`error_anatomy.py` (beside this file) reads the scored -log10 p tracks that the board used and the truth from the board's own cache. It uses the scorer's own grid (`eic_score.load_prediction`, `align`: all 23 chromosomes, 25 bp bins, blacklist bins deleted).

- Blind: `score_raw/raw/<exp>/<exp>.npy` and `score_frag20m/raw/<exp>/<exp>.npy` (Nibi `/scratch/mforooz/eicx_blind/`). The truth is the original 2019 truth, from the cache `/scratch/mforooz/eicx/moesm2/score_cache/pe/truth`. There are 12 experiments on the raw board and 9 on frag20m, because frag20m has no C38M02, C19M22 or C19M29.
- Validation: Fir `/scratch/mforooz/eicx/val/rcp_combo_w2x_unet_s0_raw` (raw board, 6 experiments) and `rcp_s0_depthcap` (20 M cap board, 4 experiments). The truth is `/scratch/mforooz/eicx/val/score_cache/truth`.
- Jobs: Nibi 29283152-29283155 and Fir 7818209-7818210. Each job used 2-6 CPUs and less than 1 h of CPU time. Outputs are in `/scratch/mforooz/eicx_blind/diag2/error_anatomy/out/` on each cluster. The JSONs are copied to `error_anatomy_out/`. The tables come from `python3 error_anatomy_tab.py <dir>`, and the recurring loci come from `python3 error_anatomy_loci.py <dir> <board>`.
- Check of the method: the script's genome-wide Pearson and Spearman equal the board's gwcorr and gwspear to 4 digits on every raw experiment (for example, C05M17 0.2647/0.4066, C05M29 0.0496/0.3753, C19M22 0.8407/0.3535, C38M02 0.5217/0.5277; board values from `score_raw/SUMMARY.md`).
- The isotonic map (a monotone non-decreasing map, fitted by pool-adjacent-violators on 4000 prediction-quantile bins) is fitted on one set of chromosomes and tested on others, in two ways. First, it is fitted on chr9 and tested on chr21. Second, it is fitted on 12 alternating chromosomes and tested genome-wide on the other 11. "In-sample" means fitted and tested on the same data, i.e. the ceiling of any monotone recalibration.

Assay codes: M02 DNase-seq, M16 H3K27ac, M17 H3K27me3, M18 H3K36me3, M20 H3K4me1, M22 H3K4me3, M29 H3K9me3. "Broad" below means H3K27me3, H3K9me3 and H3K4me1.

## Results

### 1. The Pearson failure sits on the broad marks, and a monotone map recovers most of it

Medians, raw blind board (`error_anatomy_out/raw_*.json`):

| group | n | Pearson | Spearman | Pearson, held-out chromosomes, raw | Pearson, held-out, after isotonic map | chr21 raw / after chr9 isotonic | Pearson without top 0.1 % predicted bins | nMSE | nMSE after isotonic (held-out) |
|---|---|---|---|---|---|---|---|---|---|
| broad (C05M17, C05M20, C05M29, C19M29, C28M17, C38M17, C39M17) | 7 | 0.050 | 0.374 | 0.044 | 0.230 | 0.204 / 0.405 | 0.138 | 1.55 | 0.95 |
| others (C05M18, C06M16, C19M22, C38M02, C38M22) | 5 | 0.522 | 0.460 | 0.696 | 0.752 | 0.677 / 0.728 | 0.437 | 0.78 | 0.44 |

Per experiment, raw board, held-out isotonic Pearson (raw → isotonic): C28M17 0.014 → 0.184, C39M17 0.030 → 0.226, C19M29 0.043 → 0.283, C05M29 0.044 → 0.230, C05M20 0.102 → 0.168, C05M17 0.249 → 0.378, C38M17 0.393 → 0.451. The in-sample ceiling was within 0.005 of the held-out value on every broad experiment. So the map is stable across chromosomes, i.e. it is a property of the model's output, not of a locus.

On the other marks the gain was small: C38M22 0.792 → 0.803, C06M16 0.532 → 0.533, C19M22 0.853 → 0.883.

For comparison, the affine map (that is, a + b·prediction) leaves Pearson unchanged by construction. Its held-out nMSE on the broad marks was 0.94-1.00, i.e. no better than a constant.

### 2. Two distortions make the broad-mark map non-linear

(a) **The bulk is crushed toward zero.** Raw board quantiles (prediction vs truth): median 0.0016 vs 0.111; 90 % quantile 0.014-0.032 vs 0.80-0.95 (broad marks). About 90 % of the bins therefore sit within 0.03 of zero, while their truth spreads over 0-1. Their rank order is still informative, so Spearman stays high (0.27-0.44).

(b) **A small set of false-high bins dominates the variance of the prediction.** On the broad marks the top 0.1 % of bins by prediction have a mean prediction of 3.8-26 and a mean truth of 0.18-1.8 (C05M29 3.78 vs 1.14; C05M20 22.2 vs 1.84; C19M29 8.26 vs 0.73; C28M17 26.1 vs 0.18; C39M17 6.55 vs 0.58). The prediction's maximum was 119-228, against a truth 99.9 % quantile of 3.8-15. The top 0.01 % of predicted bins (about 11,500 bins) carry 17-19 % of all squared error on C19M29 and C28M17. On C28M17 the top 0.1 % of predicted bins contribute **−0.35** of the covariance sum, so they actively pull Pearson down. Over-prediction was 70 % of the total squared error on C28M17, 38 % on C05M20 and 26 % on C19M29.

Removing these bins alone is not enough. Deleting the top 0.1 % of predicted bins raised the median broad-mark Pearson only from 0.050 to 0.138. The isotonic map raised it to 0.230, because it also spreads out the crushed bulk. On every one of the 7 broad experiments the 0.1 % cut stays below that experiment's held-out isotonic Pearson (for example C19M29 0.115 vs 0.283, C28M17 0.069 vs 0.184).

(c) **The truth's own extreme bins carry most of the squared error on the strong-signal marks.** On H3K4me3 and H3K27ac, the top 1 % of truth bins carry 97-100 % of the squared error. There the prediction under-scales the peaks: for the top 0.1 % of truth bins, the mean prediction was 68 vs a truth of 720 (C38M22), 41 vs 285 (C06M16) and 281 vs 851 (C19M22). In the MSE decomposition (MSE = bias² + (sd_pred − sd_truth)² + 2·sd_pred·sd_truth·(1 − r)), the SD mismatch was 61 % (median) of the MSE on these marks, and 90 % on C38M22. This is a dynamic-range error. It costs MSE, but Pearson stays at 0.52-0.84.

### 3. The frag20m board removes the false spikes but compresses the ranks

On the frag20m board (median over 6 broad experiments), Pearson was 0.165 (raw board, same experiments: 0.05) and Spearman 0.286 (raw: 0.374). The prediction maximum fell to 7-43. Over-prediction is 0-5 % of the squared error in the top 2,000 error bins (raw board: up to 99 %, on C28M17). The held-out isotonic Pearson was 0.203, i.e. about the same as on the raw board. So the frag20m conversion performs part of the monotone recalibration itself, and it loses Spearman at the same time.

### 4. Validation has a different error type

| | blind raw, broad | validation raw, broad (C10M17, C17M29) | blind raw, others | validation raw, others (C02M22, C03M02, C04M16, C36M18) |
|---|---|---|---|---|
| Pearson | 0.050 | 0.283 | 0.522 | 0.726 |
| held-out isotonic Pearson | 0.230 | 0.324 | 0.752 | 0.733 |
| prediction / truth median | 0.0016 / 0.111 | 0.151 / 0.170 | 0.0004 / 0.026 | 0.115 / 0.086 |
| nMSE | 1.55 | 1.01 | 0.78 | 3.59 |

On validation the bulk was not crushed: the prediction median was at the truth median. On the broad marks there was no false-spike signature: on C10M17 the top 0.1 % of predicted bins had a mean prediction of 4.99 and a mean truth of 1.99, and over-prediction was 0.02-0.17 of the squared error. So the isotonic map gains only 0.02-0.06. On the peak marks, the validation error was *over*-prediction of peaks: 99 % and 94 % of the squared error on C02M22 and C04M16, with the top 0.1 % predicted bins at 71 vs 17 and 35 vs 4.4. This gives a high nMSE (6.5-8.7) with a high Pearson (0.75). Blind peak marks are *under*-predicted. The sign of the scale error was therefore reversed between the two sets, as expected from the depth mismatch in `../BLIND_DIAG.md`. The validation Pearson on broad marks was also low in absolute terms (0.20-0.37). It ranked well there because the round-1 field is weaker; this report does not test that.

### 5. Recurring loci

Top 2,000 squared-error bins per experiment, merged into 10 kb windows (`error_anatomy_loci.py`, raw board, 12 experiments):

| window (GRCh38) | experiments where it is a top error | kind | max prediction / truth there |
|---|---|---|---|
| chr16:34,570,000-34,600,000 | 7: C05M17, C05M18, C05M20, C05M29, C19M29, C28M17, C39M17 (4 cells) | over, and under in the adjacent bin | 182 / 11.4 (over); 28.9 / 532 (under) |
| chr1:143,240,000-143,250,000 | 6: C05 ×4, C19M29, C39M17 | over | 228 / 0.13 |
| chr5:49,600,000-49,670,000 | 6: C05 ×4, C19M29, C39M17 | over | 174 / 10.3 |
| chr1:630,000-640,000 | 5: C05M18, C05M29, C19M29, C28M17, C39M17 | over | 103 / 0.12 |
| chr4:49,700,000-49,710,000 | 3: C05M18, C05M29, C19M29 | over | 124 / 0.87 |
| chr16:46,380,000-46,400,000 | 5 (C05, C19, C39) | under | 32 / 304 |
| chr2:15,940,000-16,210,000 | 3-4, all in cell C05 | under (prediction 0) | 0 / 827-931 |
| chr5:138,540,000-138,580,000; chr17:41,680,000; chr20:45,970,000; chr15:78,870,000 | 4-5: C06M16, C19M22, C38M02, C38M22 (+C05M18) | under (peak scale) | 250-360 / 1,800-4,100 |

The over-predicted windows recur across 4 cells (C05, C19, C28, C39) and across 3-4 marks. They lie next to centromeres or in a known artefact region (chr1:630 kb). On C19M29 and C28M17 they are most of the error: 96 % and 99 % of the top 2,000 error bins are over-predictions there. On the frag20m board only chr1:143.24 Mb remains, in 2 experiments. The chr2:15.9-16.2 Mb windows (the MYCN region) are cell C05 only. There the truth is very high and the prediction is 0. This fits a copy-number amplification in that cell, which the model cannot predict; I did not check the copy number.

On validation, the over-predicted windows are promoters shared by C02M22 and C04M16 (H3K4me3 and H3K27ac). They are ordinary peaks, not artefact regions.

## Cause I believe

Confidence: high for the broad marks, which carry the rank loss (gwcorr ranks 19-23 of 26). The Pearson failure there is a **monotone miscalibration of the count-to-p conversion output**, made of two parts. First, the bulk of bins is crushed to about 10⁻³ while the truth sits at about 0.1-1. Second, a few hundred to a few thousand false-high bins (up to 228) sit at artefact loci near centromeres that recur across cells and marks. A monotone map fitted on other chromosomes raised the median broad-mark Pearson from 0.05 to 0.23, and from 0.20 to 0.41 on chr21. That is close to the in-sample ceiling, and it brings the Pearson up to about 60 % of the Spearman level (0.37). Outlier removal alone recovers about one third of that gain (0.05 → 0.14). Broad noise is not the main cause, because the bin order is good (Spearman 0.27-0.44). On H3K4me3, H3K27ac and DNase-seq the Pearson is acceptable (0.52-0.84), and the MSE loss is a dynamic-range error (peaks under-scaled 3-10×).

Evidence against, or limits:
- A monotone map does not close the gap fully. The broad-mark held-out Pearson after the map (0.17-0.45) stays below the board's leading entrants on those experiments; I did not read their values here. The remaining loss is non-monotone: the false-high loci have a low truth, and a monotone map can only flatten them, not move them.
- The analysis used 12 blind and 6 validation experiments, not all 51. The 7 broad blind experiments were consistent in direction (gain +0.06 to +0.24 on every one).
- The isotonic map was fitted per experiment on that experiment's truth. A deployable recalibration must be fitted per assay on training or validation tracks. Whether it transfers to blind is untested.

## What would test it next

1. Fit one isotonic map per assay on validation (or training-cell) tracks scored through the same conversion, apply it to the blind raw tracks, and rescore the board. This is a direct test of "monotone recalibration fixes gwcorr". It needs CPU only.
2. Mask the recurring artefact windows (chr16:34.57-34.60 Mb, chr1:143.24 Mb, chr5:49.60-49.67 Mb, chr1:0.63 Mb, chr4:49.70 Mb) in the prediction and rescore, to measure the outlier share on the board itself.
3. Read the input and control counts at chr1:143.24 Mb and chr16:34.58 Mb for cells C05 and C28. This would show whether the false spikes come from the control or the average-signal input, as `../BLIND_DIAG.md` finding 5 suggests.

Note: on Fir I used 6 CPUs and 24 GB for the validation jobs instead of 2 CPUs, because Fir allows at most 4000 MB per core.
