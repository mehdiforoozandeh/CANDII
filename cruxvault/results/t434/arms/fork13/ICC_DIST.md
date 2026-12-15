# t434 fork 13: ICC distribution arms

Default `calibrated_nb`, arm `shrink_mu_keep_n`; seeds default/arm per row. Gap: arm minus default, signed so that > 0 is better; SD: the larger seed SD, or the base's seed SD for a one-seed side (I7). Base: the untransformed model (C9).

| metric | base | default | arm | gap | SD | counts | seeds |
|---|---|---|---|---|---|---|---|
| specific_variance_recovered_above_noise | 0.4336 | 0.396 | 0.4061 | 0.01 | 0.0239 | no | 1/1 |
| r_spec | 0.3671 | 0.3612 | 0.3598 | -0.00145 | 0.00531 | no | 1/1 |
| count_crps | 1.169 | 1.136 | 1.206 | -0.0703 | 0.0223 | yes | 1/1 |
| count_crps_oracle_scaled | 1.149 | 1.132 | 1.178 | -0.046 | 0.0152 | yes | 1/1 |
| count_crps_scale_error | 0.02033 | 0.004291 | 0.02863 | -0.0243 | 0.00875 | yes | 1/1 |
| count_crps_skill_vs_position_average | 0.2911 | 0.3242 | 0.254 | -0.0703 | 0.0223 | yes | 1/1 |
| correction_gap_closed_vs_depth_only_never_trained | 3.014 | 3.059 | 3.059 | 0 | 0.0574 | no | 1/1 |
| correction_crps_model | 0.803 | 0.7959 | 0.7959 | -0 | 0.00722 | no | 1/1 |
| correction_crps_model_oracle_scaled | 0.7861 | 0.7848 | 0.7848 | -0 | 0.00244 | no | 1/1 |
| correction_crps_model_scale_error | 0.01689 | 0.01115 | 0.01115 | -0 | 0.00523 | no | 1/1 |
| subset_pairs_gap_closed | 1.676 | 1.679 | 1.679 | 0 | 0.0187 | no | 1/1 |
| depth_law_abs_log2_error_never_trained | 0.1489 | 0.1344 | 0.1344 | -0 | 0.017 | no | 1/1 |
| pit_deviation_pooled | 0.03016 | 0.02136 | 0.05711 | -0.0357 | 0.0104 | yes | 1/1 |
| pit_deviation_worst_stratum | 0.08854 | 0.0828 | 0.1117 | -0.0289 | 0.00402 | yes | 1/1 |
| predicted_over_replicate_variance | 2.451 | 2.747 | 2.108 | -0.639 | 0.322 | no | 1/1 |

Verdict on `pit_deviation_pooled` with guard `count_crps`: **keep**. Seeds 1 and 2 warranted (seed-0 gap above the base's seed SD): yes.
