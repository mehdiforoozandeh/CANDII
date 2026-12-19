# Fork 8: late fusion: ridge of neighbor cell types blended at w = 0.625 (default) against no fusion (the model core alone)

Written by `tools.t434.fusion collect` (C16). Set: 43 validation targets (of 43 with a core), chr1, chr8, chr21, train-only twin `base_mm_nd_trainonly`, 3-seed arithmetic ensemble core. Both sides use the default recipe (mixed control, ceiling and rho fitted leaving the target's cell type out); each side's ceiling and rho are fitted on its own renderings. Intervals: 95 % bootstrap over cell types (10,000 draws). Rule: `R/arms/RULES.md` (I7); the default is late fusion (PI fork 8), the arm is no fusion.

**Verdict: keep (keep default).**

| metric | late fusion (default) | no fusion (arm) | arm - default [95 % CI] |
|---|---|---|---|
| floored_mean_raw_r2 | 0.2075 [0.1576, 0.2632] | 0.1967 [0.1471, 0.2552] | -0.0108 [-0.0255, 0.0064] |
| gwcorr_median | 0.6395 [0.5451, 0.7288] | 0.6322 [0.5238, 0.6747] | -0.0073 [-0.0713, 0.0278] |
| mse1obs_median | 72.1923 [21.7600, 157.1307] | 76.2005 [21.9372, 215.2310] | 4.0082 [-14.7970, 54.3506] |
| s_median | 0.3556 [0.2234, 0.4102] | 0.3562 [0.2100, 0.5246] | 0.0007 [-0.0483, 0.1210] |
| raw_r2_mean | 0.0329 [-0.3210, 0.2292] | -0.0454 [-0.3852, 0.1694] | -0.0783 [-0.1607, -0.0135] |

Seed noise: the per-seed delta (no fusion - late fusion) of floored_mean_raw_r2 (seed0, seed1, seed2, each with its own LOCO fits) is -0.0187, -0.0188, -0.0151; SD 0.0021. The ensemble delta -0.0108 is above 2 x that SD. Late fusion's per-seed floored_mean_raw_r2 is 0.2158, 0.2008, 0.2187 (SD 0.0096).

Fusion: v = expm1(0.625 log1p(v_model) + 0.375 log1p(v_ridge)); v_ridge is the ridge of `tools/t409/late.py predict` (ontology pool, 5 nearest cells, kept inputs = every training track of the target's cell in the Average), fitted on training cells only, converted to a core with T = 1e7 reads and the target's d. Every target has a ridge.

PI fork: a verdict of `replace` would overturn the PI's fork 8 default; it is reported to the PI and changes no recipe until the PI rules (RULES.md, PI forks).

Blind looks so far: 30
