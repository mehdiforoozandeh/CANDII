# Fork 6, smooth arm: geometric seed mean with no ceiling against the default

Written by `tools.t434.smooth_cap collect` (C18). Set: 43 validation targets (of 43 with a core), chr1, chr8, chr21, train-only twin `base_mm_nd_trainonly`, blacklist bins cut. Default: 3-seed arithmetic mean core, Max's ceiling fitted leaving the cell type out, rho shrink fitted leaving the cell type out (C15). Arm: 3-seed geometric mean core (`core mean --rule geometric`), no ceiling, the default's rho. Ablation: arithmetic mean core, no ceiling, the default's rho. No constant is fitted in C18. Intervals: 95 % bootstrap over cell types (10,000 draws). Rule: `R/arms/RULES.md` (I7).

**Verdict, arm (geometric_no_ceiling): keep (keep default).**

**Verdict, ablation (arithmetic_no_ceiling): keep (keep default).**

| metric | default | arm (geometric, no ceiling) | arm - default [95 % CI] | ablation (arithmetic, no ceiling) | ablation - default [95 % CI] |
|---|---|---|---|---|---|
| floored_mean_raw_r2 | 0.1967 [0.1471, 0.2552] | 0.1973 [0.1470, 0.2563] | 0.0006 [-0.0022, 0.0049] | 0.1975 [0.1470, 0.2569] | 0.0008 [-0.0030, 0.0059] |
| gwcorr_median | 0.6322 [0.5238, 0.6747] | 0.6400 [0.5238, 0.6823] | 0.0078 [-0.0031, 0.0143] | 0.6322 [0.5238, 0.6747] | 0.0000 [0.0000, 0.0000] |
| mse1obs_median | 76.2005 [21.9372, 215.2310] | 76.6127 [22.6172, 213.1323] | 0.4122 [-34.3822, 0.8072] | 76.2005 [23.6554, 215.2310] | 0.0000 [-10.2416, 0.9929] |
| s_median | 0.3562 [0.2100, 0.5246] | 0.3659 [0.2155, 0.5225] | 0.0097 [-0.0148, 0.0766] | 0.3796 [0.2216, 0.5304] | 0.0233 [0.0000, 0.1012] |
| raw_r2_mean | -0.0454 [-0.3852, 0.1694] | -0.0238 [-0.3517, 0.1771] | 0.0217 [-0.0091, 0.0752] | -0.0685 [-0.4187, 0.1607] | -0.0231 [-0.0838, 0.0045] |

Seed noise: the ensemble rule has no per-seed analog, so C18 measured no seed noise of its own. Reference, quoted from C15 `fork6/FORK6.md` (the arithmetic no-ceiling ablation, per seed): the per-seed delta of floored_mean_raw_r2 (seed0, seed1, seed2, each with its own LOCO fits) is 0.0009, -0.0064, 0.0011; SD 0.0043. The ensemble delta 0.0008 is within 2 x that SD. The default's per-seed floored_mean_raw_r2 is 0.1970, 0.1820, 0.2036 (SD 0.0111).

Ablation check: the arithmetic no-ceiling rows equal C15's `fork6/pt_fork6_no_ceiling.tsv` (yes).

PI fork 9: the arm changes the ensemble rule (fork 9, the arithmetic mean of the 3 seeds, is the PI's choice). The arm does not win under I7, so fork 9 is not in question and the default stays.

Blind looks so far: 30
