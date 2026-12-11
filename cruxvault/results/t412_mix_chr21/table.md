| arm | imputation | correction | calibration | composite_v3 | val_r_F | holdout_r_F |
|---|---|---|---|---|---|---|
| original_aug | 0.4149 (sd 0.0279, range 0.0519, n 3) | 0.5670 (sd 0.0970, range 0.1882, n 3) | 0.4056 (sd 0.0320, range 0.0627, n 3) | 0.4506 (sd 0.0399, range 0.0796, n 3) | 0.6908 (sd 0.0123, range 0.0239, n 3) | 0.5412 (sd 0.0138, range 0.0252, n 3) |
| v6r5c25__real_aug_syn_f0.1 | 0.3862 (sd 0.0498, range 0.0921, n 3) | 0.5839 (sd 0.0457, range 0.0861, n 3) | 0.5182 (sd 0.0229, range 0.0456, n 3) | 0.4686 (sd 0.0282, range 0.0505, n 3) | 0.6931 (sd 0.0072, range 0.0137, n 3) | 0.5466 (sd 0.0177, range 0.0322, n 3) |
| v6r5c25__real_aug_syn_f0.3 | 0.3800 (sd 0.0193, range 0.0352, n 3) | 0.5397 (sd 0.0255, range 0.0493, n 3) | 0.4633 (sd 0.0281, range 0.0557, n 3) | 0.4407 (sd 0.0074, range 0.0142, n 3) | 0.6971 (sd 0.0055, range 0.0099, n 3) | 0.5191 (sd 0.0231, range 0.0427, n 3) |
| v3_anchored_labelonly__real_aug_syn_f0.1 | 0.4182 (sd 0.0241, range 0.0459, n 3) | 0.6192 (sd 0.0497, range 0.0955, n 3) | 0.3784 (sd 0.0499, range 0.0995, n 3) | 0.4585 (sd 0.0249, range 0.0487, n 3) | 0.6877 (sd 0.0127, range 0.0237, n 3) | 0.5851 (sd 0.0297, range 0.0564, n 3) |

Difference of seed means against the baseline (original_aug); [SE]; call (2 SE rule)

| arm | imputation | correction | calibration | composite_v3 | val_r_F | holdout_r_F |
|---|---|---|---|---|---|---|
| v6r5c25__real_aug_syn_f0.1 | -0.0287 [0.0330] flat | +0.0168 [0.0619] flat | +0.1127 [0.0227] up | +0.0180 [0.0282] flat | +0.0022 [0.0082] flat | +0.0054 [0.0129] flat |
| v6r5c25__real_aug_syn_f0.3 | -0.0349 [0.0196] flat | -0.0273 [0.0579] flat | +0.0577 [0.0246] up | -0.0099 [0.0234] flat | +0.0062 [0.0078] flat | -0.0221 [0.0155] flat |
| v3_anchored_labelonly__real_aug_syn_f0.1 | +0.0033 [0.0213] flat | +0.0521 [0.0629] flat | -0.0272 [0.0342] flat | +0.0079 [0.0271] flat | -0.0031 [0.0102] flat | +0.0439 [0.0189] up |

Difference of seed means against the bar (v3_anchored_labelonly__real_aug_syn_f0.1); [SE]; call (2 SE rule)

| arm | imputation | correction | calibration | composite_v3 | val_r_F | holdout_r_F |
|---|---|---|---|---|---|---|
| v6r5c25__real_aug_syn_f0.1 | -0.0320 [0.0319] flat | -0.0353 [0.0390] flat | +0.1398 [0.0317] up | +0.0101 [0.0217] flat | +0.0054 [0.0084] flat | -0.0385 [0.0199] flat |
| v6r5c25__real_aug_syn_f0.3 | -0.0382 [0.0178] down | -0.0795 [0.0323] down | +0.0849 [0.0330] up | -0.0177 [0.0150] flat | +0.0094 [0.0080] flat | -0.0660 [0.0217] down |
| original_aug | -0.0033 [0.0213] flat | -0.0521 [0.0629] flat | +0.0272 [0.0342] flat | -0.0079 [0.0271] flat | +0.0031 [0.0102] flat | -0.0439 [0.0189] down |

Verdict: helps
