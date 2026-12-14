# t434 C9: ICC scores of the base (train-only, 3 seeds)

Run `O/runs_t434/base_mm_nd_trainonly/seed{0,1,2}`, scored on the 256-region confirmation set, same-view pass (eval set sha256 `4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb`), by `slurm/t434/submit_icc.sh` (job ids: `JOBS.tsv`). The two reference arms are t408's 3 seeds each (`cruxvault/results/t408/summary.json`): miniCANDI head (t401) and Max's head (t408). Values are the scorer's `macro`, as t408's `summarize.py` reads them. Mean ± SD is over 3 seeds (sample SD).

Noise rule: a difference counts only when |base mean - arm mean| > 2 x the larger of the two seed SDs; else it is a tie. Direction `ge1` is a lower-bound check: >= 1 passes, and only pass against fail counts.

| metric | axis | direction | base | miniCANDI head | base - miniCANDI | Max head | base - Max head |
|---|---|---|---|---|---|---|---|
| correction_crps_model | correction | down | 0.803 ± 0.007221 | 0.8073 ± 0.01285 | -0.004275 (tie; 2 SD 0.0257) | 0.8001 ± 0.004135 | +0.002941 (tie; 2 SD 0.01444) |
| correction_crps_model_oracle_scaled | correction | down | 0.7861 ± 0.00244 | 0.7873 ± 0.009535 | -0.001152 (tie; 2 SD 0.01907) | 0.788 ± 0.008325 | -0.00188 (tie; 2 SD 0.01665) |
| correction_crps_model_scale_error | correction | down | 0.01689 ± 0.005231 | 0.02001 ± 0.003461 | -0.003123 (tie; 2 SD 0.01046) | 0.01207 ± 0.005063 | +0.00482 (tie; 2 SD 0.01046) |
| correction_gap_closed_vs_depth_only_never_trained | correction | up | 3.014 ± 0.05736 | 3.054 ± 0.1981 | -0.04033 (tie; 2 SD 0.3963) | 3.144 ± 0.09517 | -0.13 (tie; 2 SD 0.1903) |
| count_crps | imputation | down | 1.169 ± 0.0223 | 1.292 ± 0.04023 | -0.1226 (better; 2 SD 0.08046) | 1.239 ± 0.02226 | -0.06931 (better; 2 SD 0.0446) |
| count_crps_oracle_scaled | imputation | down | 1.149 ± 0.01522 | 1.21 ± 0.01076 | -0.06087 (better; 2 SD 0.03043) | 1.221 ± 0.01748 | -0.07198 (better; 2 SD 0.03497) |
| count_crps_scale_error | imputation | down | 0.02033 ± 0.008751 | 0.08211 ± 0.02967 | -0.06177 (better; 2 SD 0.05933) | 0.01767 ± 0.004778 | +0.002661 (tie; 2 SD 0.0175) |
| count_crps_skill_vs_position_average | imputation | up | 0.2911 ± 0.0223 | 0.2707 ± 0.04023 | +0.02041 (tie; 2 SD 0.08046) | 0.324 ± 0.02226 | -0.03292 (tie; 2 SD 0.0446) |
| depth_law_abs_log2_error_never_trained | correction | down | 0.1489 ± 0.01704 | 0.1951 ± 0.03459 | -0.04622 (tie; 2 SD 0.06917) | 0.124 ± 0.002824 | +0.02484 (tie; 2 SD 0.03407) |
| pit_deviation_pooled | calibration | down | 0.03016 ± 0.01035 | 0.04312 ± 0.007441 | -0.01296 (tie; 2 SD 0.0207) | 0.03216 ± 0.008681 | -0.001999 (tie; 2 SD 0.0207) |
| pit_deviation_worst_stratum | calibration | down | 0.08854 ± 0.004021 | 0.09905 ± 0.002031 | -0.01051 (better; 2 SD 0.008042) | 0.09238 ± 0.003887 | -0.003839 (tie; 2 SD 0.008042) |
| predicted_over_replicate_variance | calibration | ge1 | 2.451 ± 0.3216 | 4.24 ± 0.447 | -1.79 (both pass; 2 SD 0.8941) | 2.357 ± 0.193 | +0.09387 (both pass; 2 SD 0.6431) |
| r_spec | imputation | up | 0.3671 ± 0.005315 | 0.3707 ± 0.001809 | -0.003529 (tie; 2 SD 0.01063) | 0.3695 ± 0.004237 | -0.002334 (tie; 2 SD 0.01063) |
| specific_variance_recovered_above_noise | imputation | up | 0.4336 ± 0.02391 | 0.5082 ± 0.008663 | -0.07463 (worse; 2 SD 0.04783) | 0.5041 ± 0.01101 | -0.07049 (worse; 2 SD 0.04783) |
| subset_pairs_gap_closed | correction | up | 1.676 ± 0.01873 | 1.672 ± 0.03891 | +0.004572 (tie; 2 SD 0.07782) | 1.695 ± 0.02221 | -0.0194 (tie; 2 SD 0.04442) |

Above the noise: against the miniCANDI head, base better on 4 and worse on 1 of 15; against Max's head, better on 2 and worse on 1 of 15.

Per-seed values (seeds 0, 1, 2):

- correction_crps_model: 0.795913, 0.802834, 0.810351
- correction_crps_model_oracle_scaled: 0.784765, 0.784709, 0.788963
- correction_crps_model_scale_error: 0.0111484, 0.0181252, 0.0213884
- correction_gap_closed_vs_depth_only_never_trained: 3.0592, 3.0333, 2.94946
- count_crps: 1.19003, 1.1457, 1.17209
- count_crps_oracle_scaled: 1.15968, 1.13153, 1.15561
- count_crps_scale_error: 0.0303495, 0.0141703, 0.0164798
- count_crps_skill_vs_position_average: 0.270303, 0.314639, 0.288248
- depth_law_abs_log2_error_never_trained: 0.134374, 0.14458, 0.167629
- pit_deviation_pooled: 0.0419954, 0.0228054, 0.0256748
- pit_deviation_worst_stratum: 0.0931827, 0.0862991, 0.0861403
- predicted_over_replicate_variance: 2.76492, 2.46467, 2.12224
- r_spec: 0.36178, 0.367229, 0.372408
- specific_variance_recovered_above_noise: 0.406062, 0.449197, 0.445524
- subset_pairs_gap_closed: 1.67883, 1.6933, 1.65614

Blind looks so far: 30
