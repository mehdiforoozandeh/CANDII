# Output, conversion and ensemble fixes for miniCANDI's EIC blind gap

Written 2026-12-08. Read-only study. No job was submitted. Paths are relative to `cruxvault/results/t406/` unless stated.

## Where the rank is lost (checked two ways)

1. Per-measure ranks of the capped blind entry (Nibi `/scratch/mforooz/t399/entry/blind_t401_seed0_cap50M/board_moesm{2,4}.tsv`, median rank among 25 entrants over 51 experiments). Original truth: mse 19, mseprom 18, msegene 18, mseenh 18, msevar 18, mse1obs 21, mse1imp 11, gwcorr 18, gwspear 2. Normalized truth: 21, 22, 22, 21, 19, 12, 18, 16, 1. Board position is 17 of 26 on both (`board_stats.tsv`). The six or seven MSE measures cost the most rank. gwspear is already won.
2. Bound from the same files: MSE after the best per-track affine map equals mse / nMSE x (1 - gwcorr^2). The entry beats the median entrant's mse on 11 of 51 (original) and 9 of 51 (normalized). With that map it would beat it on 41 and 44, and the best entrant on 19 and 20. This map is fitted on blind truth, so it is a bound only. Most MSE rank loss is level error (offset and scale).

## One track, nine measures: the conflicts

- mse, mseprom, msegene, mseenh, mse1imp and gwcorr share one optimum, the conditional mean E[y | inputs] in -log10 p space (shrunk peaks).
- mse1obs conditions on the truth's top 1 %, so it rewards taller peaks. It conflicts with mse1imp and mse. msevar is led by about 100 extreme bins (Max, key finding 3), so it also rewards extreme values.
- gwcorr gains from a convex stretch (predicted mean x 4: +0.0175 [+0.0071, +0.0254], `conversion/variants_summary_val.tsv`), but validation nMSE is already over 1 from peaks that are too tall (`../t390/val_scale_diag/SCALE_DIAG.md`). So the stretch conflicts with every MSE measure unless an affine map follows it.
- gwspear ignores every monotone map and is set by background order. A blend with the Average is the only fix below that can lower it.

## Quick wins (stored predictions or inference only, no retraining)

1. **Per-assay affine stack with the training Average: y = c + a x model + b x Average, in raw -log10 p.** Mechanism: removes level error and puts the Average's shape under weak tracks. Evidence: Max's `tcfloor` took CANDI from 14th to 1st of 26 on both boards (0.1792 against 0.3061; 0.2287 against 0.2795), gwcorr 0.2517 to 0.4666 (`baselines/TCFLOOR_NOTES.txt`; key findings 15, 16 in `mlibbrecht/01_2026-10-19_research`, `notes/key_findings.md`). On blind the EIC Average beats miniCANDI (median gwcorr 0.397 against 0.357; DNase-seq 0.796 against 0.439; `baselines/entrants_gwcorr.tsv`). The validation blend that failed (-0.0045) was an equal-weight z-score blend with the count-space Average on input-rich targets. Ocelot also added the quantile-normalized Average as a third member (PMC9075108). Moves: all MSE measures, gwcorr. Cost: predictions of the 133 training targets on chr1, chr11, chr21, about 200 CPU-h (148.5 s x 4 CPUs per chr21 unit, `fair/FAIR.md`); fit in minutes. Risk: training predictions are in-sample, so the model weight is too high; DNase-seq mse rose for 18 of 25 methods under this map (key finding 17); gwspear can fall. Fair design: fit on training targets only; test on the 43 validation tracks and on the sparse-input validation set (`sparse/`), with all 9 measures against the round-1 field.
2. **Class-level stack fitted on stored validation predictions, leave-one-cell-out.** Same map with 3 classes (broad, narrow, accessibility). No new inference; about 60 CPU-h of scoring. Risk: 1 to 3 validation tracks per assay, and no ATAC-seq track.
3. **Shape before level.** Choose the mean scale k (1, 2, 4) and the background rule per class for gwcorr, then apply fix 1. Evidence: scale 4 on broad marks +0.0254 [+0.0148, +0.0429]; genome-wide lambda +0.0103 [+0.0019, +0.0207] on sparse validation only (`sparse_diag/variants_summary_val_sparse.tsv`). Cost: about 60 CPU-h per arm.
4. **Stack weights by number of inputs.** Blind gwcorr is 0.323 with 1 input (22 tracks) and 0.463 with 4 or more. The Average's deficit shrinks from -0.057 to -0.021 on sparse validation. Fit per class and input-count band on thinned training predictions. Cost: about 200 CPU-h more. Risk: thin cells.
5. **Rank-score search.** Search (k, power, shrink, b) on validation for the 9-measure rank score, not gwcorr. Risk: over-fit on 43 tracks; the validation field has 10 entries, not 25. Cross-fit by cell.
6. **Seed ensemble (average the predicted means, then convert).** Max: N runs gain about +0.036 x (1 - 1/N) in his correlation score (key findings). Cost: about 560 CPU-h of blind inference per added seed. Moves all measures a little.

## Weak or refuted as stand-alone fixes

7. **Peak-gain map and monotone recalibration.** The oracle monotone map gains +0.0050 gwcorr on validation. Max found that a per-assay cross-fitted curve removes 0.011 of 0.111 level error, and that quantile calibration did not transfer from the Average to a real model. Fix 1 covers the linear part.
8. **Upper NB quantile; expectation against plug-in.** Expectation is null on gwcorr (-0.0001 [-0.0029, +0.0084]). A quantile acts as a mean scale: it helps mse1obs and harms mse and mse1imp.
9. **Prediction-only clip at training q99.9.** The +0.0166 came from clipping the truth too. Blind peaks are already low (top-1 % ratio 0.13), so a clip harms mse1obs and msevar.

## Retraining

10. **A second model family in the stack (gradient-boosted trees as in Ocelot) and a sharper broad-mark output.** Low recall of the top 1 % (0.277) and wide autocorrelation (28 against 9 bins) are position errors. No output map fixes them; post-hoc deconvolution has no supporting evidence here. Cost: over 1,000 CPU-h. Fair design: Ocelot's cross-validation on training cells.

## Not checked

- The Fir notes mirror path does not exist now; Max's notes were read from GitHub.
- `rankloss/` was absent.
- I did not check for stored miniCANDI predictions of training targets, or for blind predictions of other seeds.
- Max applied `tcfloor` to CANDI. I found no application to miniCANDI.
- Entrant post-processing is known from the EIC paper's Table 1 only.
- Two temporary files were written to Nibi `/tmp` during the bound and were deleted.
