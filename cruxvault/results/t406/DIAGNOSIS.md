# t406 diagnosis: miniCANDI's genome-wide correlation gap

Crux question q97. Model: miniCANDI, the extension-count retrain (Fir run `runs_t401/rcp_combo_w2x_unet_ext`, seed 0). gwcorr is the Pearson correlation between the predicted and the true -log10 p track over the 23 chromosomes. All paths below are relative to `cruxvault/results/t406/`.

Noise rule: an effect is the median of the per-track difference over the 43 scored validation tracks. Its 95 % interval comes from `tools/t406/common.paired_bootstrap` (10,000 resamples of the tracks, seed 0). An effect counts when the interval excludes 0. Every interval below was recomputed by R1 with that function from the per-track tables, and it matched the chunk's own summary file where one exists.

## Bugs found by the D1 checks

No bug was found. The rule (plan, R1) names three bug signatures. None is present on validation.

- Grid offset: the best lag is 0 for the prediction and for the floor on all 43 tracks (`decomposition/lag_scan_val.tsv`).
- Zero-filled chromosome: `n_zero_filled_chroms` is 0 on all 43 tracks. No chromosome is all zero in the prediction or in the truth (`decomposition/per_chrom_val.tsv`, 989 rows = 43 × 23).
- Window edge: the median `edge_jump_ratio` is 1.115, under the 1.5 limit (`decomposition/window_edge_val.tsv`). The observed counts give 0.999 at the same positions. So the prediction has a small step at the kept-segment boundaries. 9 of 43 tracks are over 1.5 (maximum 1.93, C13M20). The step does not cost correlation with the observed counts: median `r_mu_obs` is 0.7192 in the 32 bins next to a boundary and 0.7181 elsewhere. This is a note, not a bug.

## Validation results

Inputs and checks:
- Row counts (review note a): every per-track validation table has 43 rows, i.e. all 43 scored validation tracks. `decomposition_val.tsv` 43, `lag_scan_val.tsv` 43, `per_chrom_val.tsv` 989, `window_edge_val.tsv` 43, `anatomy/anatomy_val.tsv` 43, `conversion/variants_val.tsv` 473 = 43 × 11 variants. There was no shortfall.
- `baselines/average_route_val.tsv` has 43 rows (review note f). The 24 GB, 30 min route jobs lost no track.
- Each chunk reproduces the board: the maximum `abs_diff_board` is 1.6e-7 (D1), under 1e-6 (D2), 1.2e-11 (D3 route) and 3.1e-12 (D4 `checks_val.tsv`), against a tolerance of 0.002.
- `baselines/entrants_gwcorr.tsv`: miniCANDI has n = 51 on MOESM2 and on MOESM4 (review note e). One entrant, UIOWA_Michaelson_Lab, has n = 50 on both boards.

### 1. On validation, miniCANDI already ties the best round-1 entry

Source: `baselines/entrants_gwcorr.tsv`, board `validation`, n = 43 for every row.

| entry | median gwcorr |
|---|---|
| floor (our observed reads of the target) | 0.9231 |
| miniCANDI | 0.5988 |
| Avocado_p0 (best round-1 entry) | 0.5984 |
| Hongyang_Li_and_Yuanfang_Guan | 0.5056 |
| Average (EIC p-value Average, MOESM6) | 0.4818 |

The gap to the best round-1 entry is 0.5984 - 0.5988 = -0.0004. So on validation there is no gap to an entrant. The gap that remains is to the floor (0.9231 - 0.5988 = 0.3243). On the blind boards the same model is 0.110 below the best entrant (0.3568 against 0.4667, MOESM2, published scores in the same table). The validation board therefore does not reproduce the blind entrant gap. This report does not explain the difference, because the blind tables are not opened before the gate.

### 2. The count prediction loses most of the correlation; the conversion loses less

Source: `decomposition/decomposition_val.tsv`, medians over 43 tracks.

| measure | median |
|---|---|
| `r_floor_truth` (floor against truth) | 0.923 |
| `r_obs_truth` (observed counts against truth) | 0.828 |
| `r_mu_obs` (predicted NB mean against observed counts) | 0.718 |
| `r_pred_floor` (predicted -log10 p against the floor) | 0.659 |
| `r_pred_truth` (gwcorr) | 0.599 |
| `share_lost_count` = 1 - `r_mu_obs` | 0.282 |
| `share_lost_conversion` = `r_mu_obs` - `r_pred_floor` | 0.071 |

Both shares are descriptive, with no interval. By assay class (`decomposition/decomposition_by_assay_val.tsv`), the broad histone marks (19 tracks: H3K27me3 M17, H3K36me3 M18, H3K4me1 M20, H3K79me1 M24, H3K79me2 M25, H3K9me3 M29, H4K20me1 M32) have median gwcorr 0.412, `r_mu_obs` 0.645 and `r_pred_floor` 0.507. The narrow histone marks (23 tracks) have 0.740, 0.787 and 0.775. The one accessibility track (C03M02, M02 DNase) has 0.577. The worst assays are H3K79me1 M24 (0.139, n = 1), H3K9me3 M29 (0.243, n = 3) and H3K27me3 M17 (0.298, n = 3).

The number of inputs does not separate the tracks on validation: 40 of 43 tracks have 4 or more inputs (median 0.593), and 3 have 2 or 3 (median 0.786) (`decomposition/decomposition_by_inputs_val.tsv`). No validation track has a single input. So validation cannot test the PI's input-count effect (29 of 51 blind experiments have one input).

### 3. The prediction is over-smoothed, and its peaks are too low

Source: `anatomy/anatomy_val.tsv`, medians over 43 tracks.

| measure | prediction | floor | truth |
|---|---|---|---|
| `acf_halfwidth` (bins) | 24 | 9 | 8 |
| `top1_ratio` (track mean in the truth's top 1 % / truth mean there) | 0.480 | 1.117 | 1 |
| `top01_ratio` (same, top 0.1 %) | 0.427 | | |
| `top1_recall` (share of the truth's top 1 % in the track's own top 1 %) | 0.454 | 0.780 | |
| `r_in_peaks` (Pearson in the truth's top 1 %) | 0.422 | 0.879 | |
| `r_in_background` (Pearson outside it) | 0.323 | 0.773 | |
| `cov_share_top1` (covariance share of the truth's top 1 %) | 0.792 | | |

The prediction's autocorrelation half-width is 3 times the truth's. 24 of 43 tracks are over 2 times. The broad marks are the extreme case: median half-width 60 bins against 6 for the truth, `top1_ratio` 0.272 and `top1_recall` 0.243 (floor 0.713). The narrow marks have 21 against 9 bins, `top1_ratio` 0.729 and `top1_recall` 0.567 (floor 0.796).

Height alone explains little. The oracle monotone map (quantile matching of the prediction onto the truth on the same track, an upper bound fitted on the scored track, i.e. not a usable fix) raises gwcorr by a median of +0.0050 per track, interval [+0.0001, +0.0126], 28 of 43 tracks better. Clipping both tracks at their own q99.9 raises it by +0.0166 [+0.0075, +0.0214]. Both gains are small against the 0.324 gap to the floor. Most of the loss is in position and shape (low `top1_recall`, wide autocorrelation), not in height.

### 4. Conversion choices: a constant scale of the predicted mean helps a little

Source: `conversion/variants_summary_val.tsv` and `conversion/variants_val.tsv`. Each delta is against `entry_recomputed`, which equals the scored entry to 3.1e-12. The predicted counts are fixed.

| variant | median gwcorr | median delta | 95 % interval | tracks better |
|---|---|---|---|---|
| `predict_plug_in` | 0.5815 | -0.0030 | [-0.0078, -0.0003] | 15 |
| `predict_expectation` | 0.6006 | -0.0001 | [-0.0029, +0.0084] | 21 |
| `mu_linear` | 0.5801 | -0.0228 | [-0.0487, +0.0061] | 17 |
| `mu_log1p` | 0.3724 | -0.1748 | [-0.2943, -0.0857] | 8 |
| `fold` | 0.5378 | -0.0497 | [-0.0681, +0.0129] | 17 |
| `lambda_genome` | 0.6196 | -0.0027 | [-0.0111, +0.0115] | 20 |
| `scale_0.5` | 0.5667 | -0.0343 | [-0.0447, -0.0204] | 3 |
| `scale_2` | 0.6339 | +0.0130 | [+0.0078, +0.0189] | 35 |
| `scale_4` | 0.6347 | +0.0175 | [+0.0071, +0.0254] | 31 |

Multiplying the predicted mean by 2 or 4 before the plug-in conversion raises gwcorr. The interval excludes 0. The gain is concentrated in the broad marks: `scale_4` gives +0.0254 [+0.0148, +0.0429] on the 19 broad tracks and +0.0057 [-0.0071, +0.0219] on the 23 narrow tracks. The local control (`lambda_genome`) and the plug-in versus expectation choice do not matter within noise. The gain is 5 % of the gap to the floor.

### 5. The model beats its own Average input; a plain blend does not help

Source: `baselines/average_route_val.tsv` and `baselines/average_route_summary_val.tsv`, 43 tracks. The Average here is the count-space Average of the target assay, scaled to the target's depth and put through the scorer's own conversion.

| contrast | median delta | 95 % interval | tracks positive |
|---|---|---|---|
| `r_avg_truth` - `r_pred_truth` | -0.0569 | [-0.1036, -0.0211] | 8 |
| `r_mean_blend` - `r_pred_truth` (mean of the two z-scored tracks) | -0.0045 | [-0.0218, +0.0062] | 21 |
| `r_partial` - `r_pred_truth` (oracle: the Average signal removed from both) | -0.1960 | [-0.2841, -0.1408] | 0 |

Median `r_avg_truth` is 0.438, and median `r_pred_avg` is 0.809. The model's track is close to its Average input, but it is better than the Average against the truth. What the model adds beyond the Average carries a median partial correlation of 0.318 with the truth.

### 6. The Average does not leak the target cell

Source: `baselines/average_leak.tsv`, answer row: `target cell in training-time Average: no`. 0 of 96 validation and blind targets have a same-cell member left in the Average that the model reads. The decision is in `tools/minicandi/dataset.py` L1303 and L1315: at training time the dataset subtracts the window cell's own summed member from the Average (`s -= rate; n -= 1`).

The answer rests on two checks: the reading of that code, and a stored-sum check (the stored Average minus the rebuilt leave-target-out Average, at most 2.6e-7 on the 5 training targets). The positive control has a known defect (review note d). Its denominator is wrong when a cell has 2 or more same-cell members in a group. None of the 5 control targets has such a duplicate cell (`dup_cells_in_group` = 0). The defect affects the control only, not the answer.

### 7. tcfloor reproduction (blend target for F2)

Source: `baselines/tcfloor.tsv` and `baselines/TCFLOOR_NOTES.txt`. On the PI's MOESM2 score tables, `candi.true.none` has median gwcorr 0.2517 and `candi.true.tcfloor` 0.4666 (n = 51). These are published scores of another model (CANDI), read and not recomputed. This model's validation evidence for a blend is in section 5.

## Gate table

Validation evidence only. Each interval is `common.paired_bootstrap` over the 43 scored validation tracks. Written and committed before any `_blind` table was pulled.

| fix | rule | validation evidence | verdict |
|---|---|---|---|
| F1 conversion | pass when the best of D4's variants 2 to 8 has a `median_delta_vs_entry` interval above 0 | best variant `scale_4`: +0.0175 [+0.0071, +0.0254]; `scale_2` also passes, +0.0130 [+0.0078, +0.0189] (`conversion/variants_summary_val.tsv`) | pass |
| F2 Average blend | pass when the `r_mean_blend - r_pred_truth` interval is above 0, or the `r_avg_truth - r_pred_truth` interval is not below 0, or the training-time Average contains the target cell | blend -0.0045 [-0.0218, +0.0062], not above 0; Average minus model -0.0569 [-0.1036, -0.0211], below 0; leak no, 0 of 96 (`baselines/average_route_summary_val.tsv`, `baselines/average_leak.tsv`) | fail |
| F3 peak-height recalibration | pass when median `top1_recall` of the prediction is at least 0.5 × the floor's, and median `top1_ratio` is under 0.6, and the interval of `r_after_monotone - r_pred_truth` is above 0 | `top1_recall` 0.454 against 0.5 × 0.780 = 0.390, met; `top1_ratio` 0.480 < 0.6, met; `pred_r_after_monotone_oracle - pred_r` +0.0050 [+0.0001, +0.0126], above 0, met (`anatomy/anatomy_val.tsv`) | pass |
| F4 model-side retrain | pass when the largest validation upper bound of F1 to F3 closes less than half of the gap from the model's median to the best round-1 entry's, or the prediction's median `acf_halfwidth` is over 2 × the truth's, or the Average leaks | upper bounds +0.0175 (F1), -0.0045 (F2), +0.0050 (F3); gap to Avocado_p0 0.5984 - 0.5988 = -0.0004, so there is no gap to close and this clause is not met; `acf_halfwidth` 24 against 2 × 8 = 16, met; leak no (`baselines/entrants_gwcorr.tsv`, `anatomy/anatomy_val.tsv`) | pass |

Notes on the gate:
- F1 and F3 pass with small effects (+0.0175 and +0.0050 median gwcorr). The F3 bound is fitted on the scored track, so a usable recalibration fitted on other tracks will gain less.
- F4 passes on the smoothing clause only. On validation the model is level with the best round-1 entry, so the gap clause has nothing to close.

## Blind, descriptive

This section was written after the gate commit (sha in `GATE_WRITTEN`). It describes three existing tracks only: the capped entry, the uncapped entry and the floor. It chooses nothing, and the gate table above is unchanged. There are no bootstrap intervals over blind tracks for a fix, because no fix is scored here.

Row counts: `decomposition_blind.tsv`, `lag_scan_blind.tsv`, `window_edge_blind.tsv`, `anatomy/anatomy_blind.tsv` and `baselines/pred_vs_average_blind.tsv` have 51 rows each; `per_chrom_blind.tsv` has 1,173 = 51 × 23. There was no shortfall. The maximum `abs_diff_board` is 9.4e-8 (`decomposition_blind.tsv`).

D1 checks on blind (`decomposition/*_blind.tsv`): no chromosome is zero-filled. The median `edge_jump_ratio` is 1.328, under 1.5; 14 of 51 tracks are over 1.5. Three tracks have a non-zero best lag for the prediction with the floor at 0: C07M29 (-4), C19M20 (+4) and C39M29 (-1), i.e. two H3K9me3 M29 tracks and one H3K4me1 M20 track. Their gain at the best lag is at most 0.0019, so their lag curves are flat. This is smoothness of a broad mark, not a grid offset.

Decomposition (`decomposition/decomposition_blind.tsv`, medians over 51): gwcorr 0.357, floor 0.724, observed counts against truth 0.607, `r_mu_obs` 0.511, `r_pred_floor` 0.360. So `share_lost_count` is 0.489 (validation 0.282) and `share_lost_conversion` is 0.068 (validation 0.071). On blind the count prediction loses more, and the conversion loses the same.

Inputs (`decomposition/decomposition_by_inputs_blind.tsv`): 22 blind tracks have 1 input (median gwcorr 0.323), 21 have 2 or 3 (0.410), and 8 have 4 or more (0.463). 43 of 51 have no input of the same assay class (0.342, against 0.490 for the other 8). On validation 40 of 43 tracks have 4 or more inputs and 4 of 43 have no same-class input. The blind targets are much poorer in inputs than the validation targets. This is the most likely reason that validation shows no entrant gap and blind shows 0.110. This is a description, not a tested cause.

By assay (`decomposition/decomposition_by_assay_blind.tsv`, median gwcorr against floor): M01 ATAC 0.582 / 0.939; M02 DNase 0.439 / 0.738; M16 H3K27ac 0.487 / 0.980; M17 H3K27me3 0.235 / 0.522; M18 H3K36me3 0.512 / 0.652; M20 H3K4me1 0.275 / 0.753; M22 H3K4me3 0.742 / 0.991; M29 H3K9me3 0.210 / 0.384. The broad marks (33 tracks) have 0.275 against a floor of 0.604.

Anatomy (`anatomy/anatomy_blind.tsv`, medians over 51): `acf_halfwidth` 28 bins against 9 for the truth; `top1_ratio` 0.130 (validation 0.480); `top1_recall` 0.277 against 0.467 for the floor; `r_in_peaks` 0.235. The blind prediction is smoother and its peaks are much lower than on validation.

Prediction against its Average (`baselines/pred_vs_average_blind.tsv`, no truth opened): median `r_pred_avg` 0.828 and `rlog_pred_avg` 0.720 (validation `r_pred_avg` 0.809).

Read cap (`conversion/variants_summary_blind.tsv`): the uncapped entry minus the capped entry is +0.0001 [-0.0114, +0.0031] on MOESM2 and +0.0187 [+0.0130, +0.0238] on MOESM4. The 50 M read cap does not explain the gwcorr gap.
