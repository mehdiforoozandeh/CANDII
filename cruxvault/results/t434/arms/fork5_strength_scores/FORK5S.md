# Fork 5 arm: each library's enrichment strength as an output covariate

Written by `report.py` of this folder (C21). The arm is the trained model of `../fork5_strength/` (`tools/minicandi/strength_input.py`): the target library's normalized strand cross-correlation, standardized on the training base rows, added to the output covariate embedding. The default is `../default/pt_default.tsv`, the same recipe on the base train-only twin. Set: 43 validation targets, chr1, chr8, chr21, 3-seed arithmetic ensemble core; ceiling and rho fitted leaving the target's cell type out, refitted for each arm on its own renders. Intervals: 95 % bootstrap over cell types (10,000 draws). Rule: `../RULES.md` (I7).

**Verdict on the default: keep.**

## The library's own strength against the default (3-seed ensemble)

| metric | default | arm | arm - default [95 % CI] |
|---|---|---|---|
| floored_mean_raw_r2 | 0.1967 [0.1471, 0.2552] | 0.1903 [0.1457, 0.2416] | -0.0064 [-0.0220, 0.0073] |
| gwcorr_median | 0.6322 [0.5238, 0.6747] | 0.6197 [0.5312, 0.6984] | -0.0125 [-0.0245, 0.0223] |
| mse1obs_median | 76.2005 [21.9372, 215.2310] | 67.7987 [24.8300, 281.8152] | -8.4018 [-37.4973, 69.0654] |
| s_median | 0.3562 [0.2100, 0.5246] | 0.3053 [0.1934, 0.4598] | -0.0509 [-0.1173, 0.0030] |
| raw_r2_mean | -0.0454 [-0.3852, 0.1694] | -0.1767 [-0.7749, 0.1623] | -0.1312 [-0.4186, 0.0734] |

Seed noise: the per-seed delta of floored_mean_raw_r2 (seed0, seed1, seed2, each seed of the arm against the same seed of the default, each with its own LOCO fits) is 0.0036, -0.0036, -0.0142; SD 0.0089. The ensemble delta -0.0064 is within 2 x that SD. The arm's per-seed floored_mean_raw_r2 is 0.2006, 0.1784, 0.1894, the default's 0.1970, 0.1820, 0.2036.

The ICC board at seed 0 is not scored yet.

Blind looks so far: 32
