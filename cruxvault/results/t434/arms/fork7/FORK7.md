# Fork 7: mixed control (0.5 predicted + 0.5 class-average training control) (default) against predicted control only (ceiling and rho refitted on the predicted-control renderings)

Written by `tools.t434.arms collect` (C15). Set: 43 validation targets (of 43 with a core), chr1, chr8, chr21, train-only twin `base_mm_nd_trainonly`, 3-seed arithmetic ensemble core; ceiling and rho fitted leaving the target's cell type out. Intervals: 95 % bootstrap over cell types (10,000 draws). Rule: `R/arms/RULES.md` (I7).

**Verdict: keep (keep default).**

| metric | default | arm | arm - default [95 % CI] |
|---|---|---|---|
| floored_mean_raw_r2 | 0.1967 [0.1471, 0.2552] | 0.1853 [0.1390, 0.2449] | -0.0114 [-0.0231, 0.0028] |
| gwcorr_median | 0.6322 [0.5238, 0.6747] | 0.5676 [0.4917, 0.6626] | -0.0647 [-0.0710, 0.0044] |
| mse1obs_median | 76.2005 [21.9372, 215.2310] | 76.1821 [22.7332, 173.4231] | -0.0183 [-39.7602, 15.0201] |
| s_median | 0.3562 [0.2100, 0.5246] | 0.3074 [0.2025, 0.4612] | -0.0488 [-0.1073, 0.0044] |
| raw_r2_mean | -0.0454 [-0.3852, 0.1694] | 0.0479 [-0.1805, 0.1965] | 0.0934 [0.0098, 0.2156] |

Seed noise: the per-seed delta of floored_mean_raw_r2 (seed0, seed1, seed2, each with its own LOCO fits) is -0.0115, -0.0076, -0.0139; SD 0.0032. The ensemble delta -0.0114 is above 2 x that SD. The default's per-seed floored_mean_raw_r2 is 0.1970, 0.1820, 0.2036 (SD 0.0111).

Blind looks so far: 30
