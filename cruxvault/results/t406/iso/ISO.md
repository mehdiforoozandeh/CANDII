# Per-mark-group isotonic height calibration of the fair rendering (fair_iso)

Rebuild: `bash runall.sh`. Tool: `tools/t406/iso.py`. Jobs: `JOBS.txt`. Every number below is copied by `iso.py collect` from a table in this folder.

## Method

For each mark group (`recipe.mark_group`), g is the monotone non-decreasing map from the fair -log10 p prediction to the truth -log10 p, fitted by pool-adjacent-violators on pooled scorer bins. Each fit target gives 250,000 bins (seed 0; equal weight per target). The fold fit excludes every paired-end fold track (with the overlap C25M21, C25M26). g is linear between knots and clipped outside the fitted range. The sparse cross-fit is leave-one-cell-type-out on all 43 sparse targets, as for fair_shrink. A group with no fit target leaves the track unchanged. fair_shrink is re-materialized here (same rho as the recipe round) so that mse1obs can be measured.

| fit | group | fit targets | bins | knots | max abs diff vs sklearn |
|---|---|---|---|---|---|
| fold | accessibility | 1 | 250000 | 266 | 1.776356839e-15 |
| fold | broad active | 13 | 3250000 | 378 | 2.664535259e-15 |
| fold | repressive | 6 | 1500000 | 174 | 4.440892099e-16 |
| fold | sharp active | 21 | 5250000 | 454 | 7.105427358e-15 |

Source: `fit_iso.tsv` (LOCO fits in the same table).

## Gate (paired-end fold, pre-registered 2026-12-10 before results)

fair_iso passes if (1) the mean raw R^2 gain vs fair has a paired-bootstrap 95 % interval above 0 (10,000 resamples, seed 0), (2) the median gwcorr difference has its lower bound at or above -0.005, and (3) the median mse1obs is not higher than fair's.

- Verdict: **fail**.
- (1) mean raw R^2 gain: -0.394 [-1.279, +0.124] (n 14): fail.
- (2) median gwcorr difference: +0.0036 [-0.0071, +0.0273] (n 14): fail.
- (3) median mse1obs 92.447 vs fair 93.306: pass.
- Same rule on the sparse leave-one-cell-type-out cross-fit: fail (gain -0.224 [-0.583, -0.009] (n 43); gwcorr -0.0104 [-0.0164, +0.0011] (n 43); mse1obs 73.717 vs 69.459).

## fair_iso against fair_shrink (informational)

- pefold: mean raw R^2 -1.202 [-2.743, -0.205] (n 14); median gwcorr +0.0036 [-0.0071, +0.0273] (n 14); median mse1obs -4.226 [-98.483, +2.639] (n 14).
- sparse_loco: mean raw R^2 -0.457 [-0.965, -0.111] (n 43); median gwcorr -0.0104 [-0.0164, +0.0011] (n 43); median mse1obs -5.738 [-15.263, -2.439] (n 43).

## Arms

| set | arm | n | mean raw R^2 | median gwcorr | median MSE | median mse1obs |
|---|---|---|---|---|---|---|
| pefold | fair | 14 | -0.840 | 0.4607 | 1.758 | 93.306 |
| pefold | fair_shrink | 14 | -0.032 | 0.4607 | 1.144 | 70.915 |
| pefold | fair_iso | 14 | -1.234 | 0.4868 | 1.936 | 92.447 |
| sparse_loco | fair | 43 | -0.091 | 0.5464 | 1.158 | 69.459 |
| sparse_loco | fair_shrink | 43 | 0.142 | 0.5464 | 0.877 | 56.808 |
| sparse_loco | fair_iso | 43 | -0.315 | 0.5636 | 1.313 | 73.717 |

Source: `iso_arms.tsv`, `iso_effects.tsv`.

## Checks

- check_maxabs_vs_recipe_fair_r: 1e-10
- check_maxabs_vs_recipe_fair_r2_raw: 2e-09
- check_maxabs_vs_recipe_fair_shrink_r: 1e-10
- check_maxabs_vs_recipe_fair_shrink_r2_raw: 3.8e-10
