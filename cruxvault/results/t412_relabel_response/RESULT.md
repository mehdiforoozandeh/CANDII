# Covariate-response test of the label-only control arm (t412, D23, D25)

What each arm contains:

- test arm `v3_anchored_labelonly__real_aug_syn_f0.1`: label-only control arm (v3, share 0.1): real training rows and their augmented views plus version-3 anchored planted-biology synthetic tracks generated with label-only priors, at a synthetic window share of 0.1. The views of one synthetic track differ only in their covariate labels and the read-length / run-type mappability those labels imply (tools/t412/SYNTHGEN.md, "Shape variation and the label-only control"). It is not real tracks with synthetic labels. D25: registered as "planted-biology synthetic (v3, label variation only)", the bar the v6 generator must beat.
- base arm `original_aug`: baseline: real training rows and their augmented views (knob views), no synthetic tracks.

Checkpoints: `v3_anchored_labelonly__real_aug_syn_f0.1` seeds [0, 1, 2, 3, 4, 5]; `original_aug` seeds [0, 1, 2, 3, 4, 5]. Existing checkpoints only; no training.

Method (`tools/t412/relabel_response.py`, docstring). Each run predicts the parent target twice from the same inputs: once with the parent's covariate labels, once with the view's labels. The predicted response is the log ratio of the predicted stratum sums. The real response is the log ratio of the real view and parent stratum sums. Strata are 9 mappability and 12 parent-signal strata on chr21 (valid bins minus the blacklist; a stratum needs >= 100 parent reads). r = Pearson over strata. gain_none = RMSE of a no-response model minus RMSE of the run (> 0 is better). gain_null = the same against a depth-only response (the read-count ratio in every stratum). The real response is taken against the depth-matched null (the parent at the view's read count), which removes the sampling artifact of parent-signal strata. A value is the mean over experiments of seed-mean pair scores, with a 95 % bootstrap interval over experiments. diff = test - base, per experiment. floor = the first half of an arm's seeds minus the second half (noise floor of a 3-seed mean; a 6-seed arm mean has about 1/sqrt(2) of it). Fold experiments excluded: 15.

| key | exps | pairs | metric | test | base | diff (test - base) | floor test | floor base |
|---|---|---|---|---|---|---|---|---|
| readlen | 6 | 11 | r | +0.751 [+0.603, +0.883] | +0.752 [+0.480, +0.907] | -0.001 [-0.155, +0.169] | +0.079 [-0.228, +0.383] | +0.057 [-0.072, +0.210] |
| readlen | 6 | 11 | gain_none | +0.120 [+0.073, +0.163] | +0.099 [+0.066, +0.127] | +0.021 [+0.001, +0.042] | +0.008 [-0.037, +0.054] | +0.019 [-0.010, +0.045] |
| readlen | 6 | 11 | gain_null | +0.096 [+0.049, +0.140] | +0.075 [+0.043, +0.104] | +0.021 [+0.001, +0.042] | +0.008 [-0.037, +0.054] | +0.019 [-0.010, +0.045] |
| depth0.50 | 35 | 35 | r | +0.022 [-0.143, +0.186] | -0.040 [-0.209, +0.128] | +0.062 [+0.004, +0.121] | +0.015 [-0.115, +0.142] | -0.094 [-0.199, +0.007] |
| depth0.50 | 35 | 35 | gain_none | +0.564 [+0.543, +0.584] | +0.570 [+0.553, +0.586] | -0.005 [-0.016, +0.005] | +0.016 [-0.006, +0.040] | -0.004 [-0.021, +0.014] |
| depth0.50 | 35 | 35 | gain_null | -0.092 [-0.115, -0.071] | -0.087 [-0.105, -0.069] | -0.005 [-0.016, +0.005] | +0.016 [-0.006, +0.040] | -0.004 [-0.021, +0.014] |
| depth0.25 | 35 | 35 | r | +0.039 [-0.155, +0.230] | +0.045 [-0.163, +0.249] | -0.006 [-0.070, +0.060] | +0.035 [-0.084, +0.171] | +0.011 [-0.049, +0.077] |
| depth0.25 | 35 | 35 | gain_none | +1.075 [+1.024, +1.125] | +1.088 [+1.038, +1.138] | -0.013 [-0.037, +0.011] | +0.027 [-0.019, +0.076] | -0.015 [-0.053, +0.024] |
| depth0.25 | 35 | 35 | gain_null | -0.254 [-0.304, -0.205] | -0.241 [-0.288, -0.195] | -0.013 [-0.037, +0.011] | +0.027 [-0.019, +0.076] | -0.015 [-0.053, +0.024] |
| depth0.125 | 35 | 35 | r | -0.003 [-0.210, +0.202] | -0.001 [-0.205, +0.203] | -0.002 [-0.049, +0.045] | +0.035 [-0.037, +0.105] | -0.067 [-0.144, -0.007] |
| depth0.125 | 35 | 35 | gain_none | +1.525 [+1.446, +1.602] | +1.531 [+1.450, +1.613] | -0.006 [-0.045, +0.033] | +0.038 [-0.026, +0.103] | -0.042 [-0.093, +0.011] |
| depth0.125 | 35 | 35 | gain_null | -0.443 [-0.518, -0.367] | -0.437 [-0.517, -0.355] | -0.006 [-0.045, +0.033] | +0.038 [-0.026, +0.103] | -0.042 [-0.093, +0.011] |
| nodedup | 35 | 35 | r | +0.132 [+0.027, +0.231] | +0.181 [+0.087, +0.274] | -0.049 [-0.141, +0.048] | +0.020 [-0.060, +0.104] | -0.010 [-0.126, +0.101] |
| nodedup | 35 | 35 | gain_none | +0.060 [-0.020, +0.168] | +0.062 [-0.022, +0.172] | -0.002 [-0.026, +0.021] | +0.008 [-0.015, +0.030] | -0.030 [-0.066, +0.004] |
| nodedup | 35 | 35 | gain_null | -0.097 [-0.122, -0.077] | -0.095 [-0.119, -0.075] | -0.002 [-0.026, +0.021] | +0.008 [-0.015, +0.030] | -0.030 [-0.066, +0.004] |
| mapq0 | 35 | 35 | r | +0.976 [+0.964, +0.986] | +0.981 [+0.972, +0.988] | -0.005 [-0.015, +0.000] | +0.008 [-0.002, +0.027] | -0.001 [-0.003, -0.000] |
| mapq0 | 35 | 35 | gain_none | +1.313 [+1.203, +1.421] | +1.342 [+1.244, +1.437] | -0.029 [-0.076, +0.012] | -0.008 [-0.065, +0.050] | -0.068 [-0.113, -0.027] |
| mapq0 | 35 | 35 | gain_null | +1.202 [+1.103, +1.300] | +1.231 [+1.143, +1.315] | -0.029 [-0.076, +0.012] | -0.008 [-0.065, +0.050] | -0.068 [-0.113, -0.027] |

Size of the real response beyond depth (RMS of real - log p, natural log), and its sampling floor (SD of the null over strata):

| key | real_excess | null_noise | key verdict (test vs base) |
|---|---|---|---|
| readlen | +0.332 [+0.294, +0.376] | +0.003 [+0.002, +0.004] | mixed |
| depth0.50 | +0.037 [+0.031, +0.043] | +0.018 [+0.015, +0.023] | mixed |
| depth0.25 | +0.061 [+0.048, +0.077] | +0.028 [+0.023, +0.034] | does not respond |
| depth0.125 | +0.121 [+0.094, +0.151] | +0.047 [+0.036, +0.060] | does not respond |
| nodedup | +0.049 [+0.035, +0.064] | +0.004 [+0.003, +0.005] | does not respond |
| mapq0 | +1.656 [+1.543, +1.763] | +0.007 [+0.005, +0.009] | does not respond |

Verdict rule (key `readlen`, test arm against base arm): `responds` when the 95 % intervals of both the r difference and the gain_none difference lie above 0; `does not respond` when neither does; `mixed` when exactly one does.

Verdict: mixed
