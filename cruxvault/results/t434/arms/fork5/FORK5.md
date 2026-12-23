# Fork 5: rho shrink x -> m + rho (x - m) (default) against no shrink (rho = 1), same ceiling

Written by `tools.t434.arms collect` (C15). Set: 43 validation targets (of 43 with a core), chr1, chr8, chr21, train-only twin `base_mm_nd_trainonly`, 3-seed arithmetic ensemble core; ceiling and rho fitted leaving the target's cell type out. Intervals: 95 % bootstrap over cell types (10,000 draws). Rule: `R/arms/RULES.md` (I7).

**Verdict: keep (keep default).**

| metric | default | arm | arm - default [95 % CI] |
|---|---|---|---|
| floored_mean_raw_r2 | 0.1967 [0.1471, 0.2552] | 0.2068 [0.1463, 0.2645] | 0.0102 [-0.0371, 0.0478] |
| gwcorr_median | 0.6322 [0.5238, 0.6747] | 0.6322 [0.5238, 0.6747] | -0.0000 [-0.0000, 0.0000] |
| mse1obs_median | 76.2005 [21.9372, 215.2310] | 56.6030 [26.0739, 355.9503] | -19.5975 [-31.6688, 170.1467] |
| s_median | 0.3562 [0.2100, 0.5246] | 0.5651 [0.3657, 0.8586] | 0.2089 [0.1390, 0.3492] |
| raw_r2_mean | -0.0454 [-0.3852, 0.1694] | -0.8076 [-1.8316, -0.1040] | -0.7622 [-1.4787, -0.2573] |

Seed noise: the per-seed delta of floored_mean_raw_r2 (seed0, seed1, seed2, each with its own LOCO fits) is 0.0179, 0.0196, -0.0006; SD 0.0112. The ensemble delta 0.0102 is within 2 x that SD. The default's per-seed floored_mean_raw_r2 is 0.1970, 0.1820, 0.2036 (SD 0.0111).

Blind looks so far: 30
