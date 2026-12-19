# Fork 6: Max's ceiling rule on the core (default) against no ceiling, same rho shrink

Written by `tools.t434.arms collect` (C15). Set: 43 validation targets (of 43 with a core), chr1, chr8, chr21, train-only twin `base_mm_nd_trainonly`, 3-seed arithmetic ensemble core; ceiling and rho fitted leaving the target's cell type out. Intervals: 95 % bootstrap over cell types (10,000 draws). Rule: `R/arms/RULES.md` (I7).

**Verdict: keep (keep default).**

| metric | default | arm | arm - default [95 % CI] |
|---|---|---|---|
| floored_mean_raw_r2 | 0.1967 [0.1471, 0.2552] | 0.1975 [0.1470, 0.2569] | 0.0008 [-0.0030, 0.0059] |
| gwcorr_median | 0.6322 [0.5238, 0.6747] | 0.6322 [0.5238, 0.6747] | 0.0000 [0.0000, 0.0000] |
| mse1obs_median | 76.2005 [21.9372, 215.2310] | 76.2005 [23.6554, 215.2310] | 0.0000 [-10.2416, 0.9929] |
| s_median | 0.3562 [0.2100, 0.5246] | 0.3796 [0.2216, 0.5304] | 0.0233 [0.0000, 0.1012] |
| raw_r2_mean | -0.0454 [-0.3852, 0.1694] | -0.0685 [-0.4187, 0.1607] | -0.0231 [-0.0838, 0.0045] |

Seed noise: the per-seed delta of floored_mean_raw_r2 (seed0, seed1, seed2, each with its own LOCO fits) is 0.0009, -0.0064, 0.0011; SD 0.0043. The ensemble delta 0.0008 is within 2 x that SD. The default's per-seed floored_mean_raw_r2 is 0.1970, 0.1820, 0.2036 (SD 0.0111).

Stated deviation from fork 6's wording (plan C15): the ceiling is fitted on the validation libraries only. They are held out from the train-only twin; the training libraries are not, so a ceiling fitted on them would be in-sample, and held-out training folds (5 fold trainings, about 365 CPU-h) were not run. An assay with fewer than 2 validation libraries (in the LOCO fit: in the other cell types) gets no ceiling (MIN_FIT = 2).

Blind looks so far: 30
