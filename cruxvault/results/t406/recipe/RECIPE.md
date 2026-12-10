# Max's sprint-27 recipe on miniCANDI (validation data only)

Rebuild: `bash runall.sh`. Tool: `tools/t406/recipe.py`. Jobs: `JOBS.txt`. Every number below is copied by `recipe.py collect` from a table in this folder.

## Fairness note

Max chose the recipe's design (the three steps, the cap rule, the shrink) with blind scores in sight (his report, section 2, "Registration"). Here no blind track was predicted, scored or read. Every fitted number used on the paired-end fold comes from the sparse validation targets with the fold's tracks removed, and the test is on the 14 targets of the paired-end hold-out fold. No model was trained.

## Fit and test overlap

The 43 sparse targets and the 14 fold targets share 2 tracks (C25M21, C25M26). The first collect fitted on all 43, so those tracks were in both the fit and the test. The fix: every fold track is dropped from the fit set before the ceilings and rho are fitted, so the fold-gated fits use 41 (dropped PE fold tracks: C25M21,C25M26) sparse targets. The leave-one-cell-type-out cross-fit still uses all 43 sparse targets, because it tests on the sparse set only.

## Deviations

- Requested processing feeds the target's whole own covariate row: depth, read length, run type and deduplication, and also its lab, platform, donor and antibody ids. Max's request changes only the processing record.
- The lambda stays the fair protocol's predicted control (class-typical covariates, 50 M reads), rescaled by the depth ratio in the conversion.
- The ceiling rule uses mean r^2, as Max's code does.

## Mapping of Max's steps onto our pipeline

1. Cap. Max caps his core value (fold enrichment before deduplication) per assay. Our core value is the predicted Negative Binomial mean mu of the extension counts, taken as a fold over its own genome-wide mean, v = mu / mean(mu). The cap writes min(mu, c x mean(mu)) before the frozen count-to-p conversion. Grid and rule as in Max's `ceiling_cal.py`: c in 5, 10, ..., 1280 or none; per assay, the largest c whose mean r^2 over the fit targets is within 0.005 of the best; none if no ceiling helps. Max's code uses mean r^2; his report says correlation. An assay with fewer than 2 fit targets gets no cap.
2. Requested processing. The count pass uses the target's own encoded covariate row (all 11 columns, as `predict.py` feeds it), and the conversion uses the target's own `depth_reads`, `read_length` and `ext.tsv` extsize. The lambda is the fair protocol's predicted control (class-typical covariates, 50 M reads); the conversion rescales it by the depth ratio. So the step changes the processing and the target covariates, and keeps the control route of the baseline. The sparse set reuses the stored own-covariate counts of the sparse entry; the PE fold needed a new count pass with the fold-0 model.
3. Shrink. prediction = m + rho (rendering - m) on the raw -log10 p track, m the rendering's mean over the scorer's bins. rho per mark group = the mean over the group's fit targets of max(r, 0) of the uncapped requested rendering (Max's `fit_val.py`), not refitted after the cap. Groups follow Max's `olib.GROUPS`; an assay not in them takes the group of its class (narrow histone: sharp active; broad histone: broad active). The shrink leaves gwcorr unchanged.

## Fitted numbers (source: sparse validation targets without the fold tracks)

| assay | fit targets | ceiling | best ceiling | reason |
|---|---|---|---|---|
| DNase-seq | 1 | none |  | fewer than 2 fit targets |
| H2AFZ | 2 | none | 80 | no ceiling helps |
| H2AK5ac | 1 | none |  | fewer than 2 fit targets |
| H2BK12ac | 1 | none |  | fewer than 2 fit targets |
| H2BK15ac | 1 | none |  | fewer than 2 fit targets |
| H2BK5ac | 1 | none |  | fewer than 2 fit targets |
| H3K14ac | 1 | none |  | fewer than 2 fit targets |
| H3K18ac | 1 | none |  | fewer than 2 fit targets |
| H3K27ac | 3 | none | inf | no ceiling helps |
| H3K27me3 | 3 | 5 | 5 | rule |
| H3K36me3 | 3 | none | 20 | no ceiling helps |
| H3K4ac | 1 | none |  | fewer than 2 fit targets |
| H3K4me1 | 3 | 10 | 10 | rule |
| H3K4me2 | 2 | none | inf | no ceiling helps |
| H3K4me3 | 3 | none | inf | no ceiling helps |
| H3K79me1 | 1 | none |  | fewer than 2 fit targets |
| H3K79me2 | 3 | none | 20 | no ceiling helps |
| H3K9ac | 2 | none | inf | no ceiling helps |
| H3K9me3 | 3 | none | inf | no ceiling helps |
| H4K20me1 | 3 | none | 40 | no ceiling helps |
| H4K8ac | 1 | none |  | fewer than 2 fit targets |
| H4K91ac | 1 | none |  | fewer than 2 fit targets |

Source: `fit_ceilings.tsv` (curves in `grid_sparse.tsv`).

| mark group | fit targets | rho | min | max |
|---|---|---|---|---|
| accessibility | 11 | 0.696 | 0.389 | 0.914 |
| broad active | 13 | 0.529 | 0.204 | 0.806 |
| repressive | 6 | 0.302 | 0.156 | 0.427 |
| sharp active | 21 | 0.614 | 0.298 | 0.914 |

Source: `fit_rho.tsv`.

## Gate (paired-end fold, 14 targets)

Fixed before the result: the recipe passes when the mean raw R^2 gain over the fair protocol has a 95 % interval above 0 and the median gwcorr difference has its lower bound at or above -0.005.

- Verdict: **fail**.
- Mean raw R^2 gain: +0.708 [-0.227, +1.742] (n 14).
- Median gwcorr difference: +0.0261 [+0.0029, +0.0401] (n 14).
- The same rule on the leave-one-cell-type-out cross-fit of sparse validation: fail (gain -0.366 [-1.178, +0.237] (n 43); gwcorr -0.0133 [-0.0303, -0.0038] (n 43)).

## Fair-protocol shrink arm (added after the recipe result)

Added on 2026-12-10 at review, after the recipe's result was known. The fair-protocol rendering, with no requested processing and no cap, shrunk as m + rho (x - m). rho per mark group is the mean of max(r, 0) of the fair rendering over the group's sparse fit targets, fold tracks excluded. The gate is the recipe's. The shrink leaves gwcorr unchanged.

| mark group | fit targets | rho (fair) | min | max |
|---|---|---|---|---|
| accessibility | 11 | 0.723 | 0.420 | 0.925 |
| broad active | 13 | 0.528 | 0.311 | 0.778 |
| repressive | 6 | 0.286 | 0.093 | 0.431 |
| sharp active | 21 | 0.621 | 0.376 | 0.925 |

Source: `fit_rho_fair.tsv`.

- Verdict on the paired-end fold: **pass**.
- Mean raw R^2 gain over fair: +0.808 [+0.236, +1.503] (n 14); median gwcorr difference: +0.0000 [+0.0000, +0.0000] (n 14).
- Recipe against this arm: mean raw R^2 -0.100 [-0.662, +0.323] (n 14); median gwcorr +0.0261 [+0.0029, +0.0401] (n 14).
- Sparse leave-one-cell-type-out: pass (gain +0.233 [+0.077, +0.414] (n 43); gwcorr +0.0000 [+0.0000, +0.0000] (n 43)).

## Broad-mark scale arm (added after the first result)

Added on 2026-12-10, after the first slip, by the decision "Broad-mark conversion scale joins the recipe round as a combined arm" (`DECISIONS.md` on the working branch). On broad histone marks only, the requested counts are capped at the recipe's ceiling and converted as k x (mu + 1e-6) with k = 4 (the correlation round's scale arm, plug-in -log10 p), then shrunk with a rho refitted on the sparse targets' scaled, uncapped renderings. Narrow marks keep the recipe unchanged. It is re-scoring only. k = 4 was chosen on sparse validation (the correlation round's choice), so the sparse cross-fit below is in-sample for k, and only the paired-end fold is evidence for this arm. The gate is the recipe's.

| mark group | fit targets | rho (scaled) | min | max |
|---|---|---|---|---|
| broad active | 13 | 0.539 | 0.246 | 0.797 |
| repressive | 6 | 0.324 | 0.177 | 0.445 |

Source: `fit_rho_k4.tsv`.

- Verdict on the paired-end fold: **fail**.
- Mean raw R^2 gain over fair: -100.820 [-182.379, -31.881] (n 14); median gwcorr difference: +0.0271 [+0.0094, +0.0420] (n 14).
- Against the recipe: mean raw R^2 -101.528 [-183.194, -32.915] (n 14); median gwcorr +0.0000 [+0.0000, +0.0120] (n 14).
- Broad histone targets only, against fair: mean raw R^2 -235.865 [-338.246, -138.657] (n 6); median gwcorr +0.0372 [+0.0259, +0.0852] (n 6).
- Sparse cross-fit (in-sample for k): fail (gain -75.451 [-143.667, -23.071] (n 43); gwcorr -0.0093 [-0.0268, +0.0147] (n 43)).
- The shrink pulls the track toward its own mean, so it does not undo the mean shift that the scale adds; the offset column of the arms table below carries that error.

## Arms on the paired-end fold

| arm | n | mean raw R^2 | attainable r^2 | lost to height | offset | median gwcorr | median MSE |
|---|---|---|---|---|---|---|---|
| fair | 14 | -0.840 | 0.222 | 1.048 | 0.014 | 0.461 | 1.758 |
| fair_shrink | 14 | -0.032 | 0.222 | 0.240 | 0.014 | 0.461 | 1.144 |
| requested | 14 | -1.222 | 0.239 | 1.443 | 0.017 | 0.492 | 2.769 |
| requested_shrink | 14 | -0.132 | 0.239 | 0.353 | 0.017 | 0.492 | 0.995 |
| recipe | 14 | -0.131 | 0.239 | 0.353 | 0.017 | 0.492 | 0.995 |
| recipe_k4 | 14 | -101.660 | 0.246 | 37.283 | 64.622 | 0.492 | 21.679 |

raw R^2 = attainable - lost to height - offset (offset: the squared mean difference over the truth variance). Source: `recipe_arms.tsv`.

| step | vs | mean raw R^2 gain | median gwcorr diff | median MSE diff |
|---|---|---|---|---|
| requested | fair | -0.382 [-2.309, +1.206] (n 14) | +0.0250 [+0.0029, +0.0401] (n 14) | +0.069 [-0.452, +0.992] (n 14) |
| requested_shrink | fair | +0.708 [-0.227, +1.742] (n 14) | +0.0250 [+0.0029, +0.0401] (n 14) | -0.145 [-0.804, +0.279] (n 14) |
| recipe | fair | +0.708 [-0.227, +1.742] (n 14) | +0.0261 [+0.0029, +0.0401] (n 14) | -0.146 [-0.804, +0.279] (n 14) |
| requested_shrink | requested | +1.090 [+0.253, +2.238] (n 14) | +0.0000 [+0.0000, +0.0000] (n 14) | -0.216 [-1.758, -0.025] (n 14) |
| recipe | requested_shrink | +0.000 [+0.000, +0.000] (n 14) | +0.0000 [+0.0000, +0.0000] (n 14) | +0.000 [+0.000, +0.000] (n 14) |
| recipe_k4 | fair | -100.820 [-182.379, -31.881] (n 14) | +0.0271 [+0.0094, +0.0420] (n 14) | +5.333 [-0.360, +81.477] (n 14) |
| recipe_k4 | recipe | -101.528 [-183.194, -32.915] (n 14) | +0.0000 [+0.0000, +0.0120] (n 14) | +0.000 [+0.000, +81.709] (n 14) |
| fair_shrink | fair | +0.808 [+0.236, +1.503] (n 14) | +0.0000 [+0.0000, +0.0000] (n 14) | -0.053 [-0.421, +0.358] (n 14) |
| recipe | fair_shrink | -0.100 [-0.662, +0.323] (n 14) | +0.0261 [+0.0029, +0.0401] (n 14) | -0.029 [-0.441, +0.291] (n 14) |

Source: `recipe_effects.tsv` (mean: bootstrap of the mean; medians: `common.paired_bootstrap`; 10,000 resamples, seed 0).

Per assay class, each arm against fair:

| arm | class | n | mean raw R^2 gain | median gwcorr diff |
|---|---|---|---|---|
| recipe | broad_histone | 6 | +1.034 [+0.074, +2.070] (n 6) | +0.0341 [+0.0094, +0.0530] (n 6) |
| recipe | narrow_histone | 8 | +0.464 [-0.955, +2.192] (n 8) | +0.0176 [-0.0412, +0.0356] (n 8) |
| fair_shrink | broad_histone | 6 | +1.044 [+0.300, +1.867] (n 6) | +0.0000 [+0.0000, +0.0000] (n 6) |
| fair_shrink | narrow_histone | 8 | +0.631 [-0.043, +1.673] (n 8) | +0.0000 [+0.0000, +0.0000] (n 8) |
| recipe_k4 | broad_histone | 6 | -235.865 [-338.246, -138.657] (n 6) | +0.0372 [+0.0259, +0.0852] (n 6) |
| recipe_k4 | narrow_histone | 8 | +0.464 [-0.955, +2.192] (n 8) | +0.0176 [-0.0412, +0.0356] (n 8) |

## Arms on the sparse validation, leave one cell type out

| arm | n | mean raw R^2 | attainable r^2 | lost to height | offset | median gwcorr | median MSE |
|---|---|---|---|---|---|---|---|
| fair | 43 | -0.091 | 0.335 | 0.396 | 0.030 | 0.546 | 1.158 |
| fair_shrink | 43 | 0.142 | 0.335 | 0.163 | 0.030 | 0.546 | 0.877 |
| requested | 43 | -2.245 | 0.334 | 2.520 | 0.059 | 0.583 | 1.583 |
| requested_shrink | 43 | -0.459 | 0.334 | 0.735 | 0.059 | 0.583 | 1.004 |
| recipe | 43 | -0.457 | 0.335 | 0.733 | 0.059 | 0.583 | 1.004 |
| recipe_k4 | 43 | -75.542 | 0.337 | 38.345 | 37.534 | 0.583 | 4.776 |

raw R^2 = attainable - lost to height - offset (offset: the squared mean difference over the truth variance). Source: `recipe_arms.tsv`.

| step | vs | mean raw R^2 gain | median gwcorr diff | median MSE diff |
|---|---|---|---|---|
| requested | fair | -2.154 [-4.764, -0.220] (n 43) | -0.0102 [-0.0297, -0.0038] (n 43) | +0.024 [-0.033, +0.241] (n 43) |
| requested_shrink | fair | -0.368 [-1.180, +0.233] (n 43) | -0.0102 [-0.0297, -0.0038] (n 43) | +0.023 [-0.072, +0.158] (n 43) |
| recipe | fair | -0.366 [-1.178, +0.237] (n 43) | -0.0133 [-0.0303, -0.0038] (n 43) | -0.014 [-0.072, +0.158] (n 43) |
| requested_shrink | requested | +1.786 [+0.408, +3.618] (n 43) | +0.0000 [+0.0000, +0.0000] (n 43) | +0.012 [-0.040, +0.070] (n 43) |
| recipe | requested_shrink | +0.002 [-0.002, +0.008] (n 43) | +0.0000 [+0.0000, +0.0000] (n 43) | +0.000 [+0.000, +0.000] (n 43) |
| recipe_k4 | fair | -75.451 [-143.667, -23.071] (n 43) | -0.0093 [-0.0268, +0.0147] (n 43) | +1.054 [+0.108, +4.422] (n 43) |
| recipe_k4 | recipe | -75.086 [-143.075, -22.872] (n 43) | +0.0000 [+0.0000, +0.0000] (n 43) | +0.000 [+0.000, +2.658] (n 43) |
| fair_shrink | fair | +0.233 [+0.077, +0.414] (n 43) | +0.0000 [+0.0000, +0.0000] (n 43) | +0.019 [-0.062, +0.066] (n 43) |
| recipe | fair_shrink | -0.599 [-1.407, -0.016] (n 43) | -0.0133 [-0.0303, -0.0038] (n 43) | -0.013 [-0.078, +0.095] (n 43) |

Source: `recipe_effects.tsv` (mean: bootstrap of the mean; medians: `common.paired_bootstrap`; 10,000 resamples, seed 0).

Per assay class, each arm against fair:

| arm | class | n | mean raw R^2 gain | median gwcorr diff |
|---|---|---|---|---|
| recipe | accessibility | 1 | -0.116 (n 1, no interval) | -0.0727 (n 1, no interval) |
| recipe | broad_histone | 19 | -0.474 [-1.603, +0.290] (n 19) | -0.0057 [-0.0247, +0.0632] (n 19) |
| recipe | narrow_histone | 23 | -0.287 [-1.514, +0.505] (n 23) | -0.0170 [-0.0331, -0.0092] (n 23) |
| fair_shrink | accessibility | 1 | -0.077 (n 1, no interval) | +0.0000 (n 1, no interval) |
| fair_shrink | broad_histone | 19 | +0.328 [+0.119, +0.561] (n 19) | +0.0000 [+0.0000, +0.0000] (n 19) |
| fair_shrink | narrow_histone | 23 | +0.168 [-0.049, +0.459] (n 23) | +0.0000 [+0.0000, +0.0000] (n 23) |
| recipe_k4 | accessibility | 1 | -0.116 (n 1, no interval) | -0.0727 (n 1, no interval) |
| recipe_k4 | broad_histone | 19 | -170.405 [-308.759, -58.880] (n 19) | +0.0147 [-0.0150, +0.0461] (n 19) |
| recipe_k4 | narrow_histone | 23 | -0.287 [-1.514, +0.505] (n 23) | -0.0170 [-0.0331, -0.0092] (n 23) |

## Checks

| check | value |
|---|---|
| check_fair_reconvert_maxabs | 0 |
| check_shrink_mse_rel_max | 1.223728113e-11 |
| check_shrink_gwcorr_abs_max | 7.593925488e-14 |
| check_sparse_fair_gwcorr_vs_fair_board_maxabs | 0.0002123938 over 43 tracks |
| check_pefold_fair_gwcorr_vs_proxy_maxabs | 0 over 14 tracks |
| check_sparse_requested_cov_vs_s1_entry | differ: C25M26 |

`check_fair_reconvert_maxabs`: our call of the frozen conversion on the fair counts against the stored fair raw track. `check_shrink_*`: a shrink at slope 0.5 materialized and scored, against the analytic form. `check_pefold_fair_gwcorr_vs_proxy_maxabs`: our fair gwcorr against `pefold_run/proxy_per_target.tsv`; the sparse one against `fair/fair_val_per_target.tsv` (board scorer). `check_sparse_requested_cov_vs_s1_entry`: our requested depth and extsize against the own-covariate sparse entry (`sparse/tracks_sparse.tsv`). That entry converted C25M26 with the `pooled.uniform.se` row, while its count pass (and ours) used the eval set's target row `br1.uniform.base`; we convert with the row the counts were predicted for.

A cross-check of the scaled fair rendering against the correlation round's committed table was dropped: that table lives on a commit that is not an ancestor of this branch.

## Differences from Max's recipe

- Max fixed the ceilings with the Average as the imputer and applied them to miniCANDI; here the ceilings and rho are fitted on miniCANDI's own renderings of the sparse targets.
- Max's core value is a 2 %-quantized block mean of the fold enrichment; ours is the per-bin NB mean over its genome-wide mean.
- Max's requested processing changes only the processing record; ours also feeds the target's own lab, platform, antibody and donor ids, because the stored sparse counts were predicted that way and a processing-only re-prediction of 43 targets did not fit the budget.
- Max's rho comes from validation libraries; ours from the sparse validation targets (thinned inputs), the set the fair protocol is tuned on.

