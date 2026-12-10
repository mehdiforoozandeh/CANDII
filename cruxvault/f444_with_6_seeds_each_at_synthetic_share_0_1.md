---
id: f444
type: finding
schema: 3
title: With 6 seeds each at synthetic share 0.1, the label-only control (real…
parent: h112
direction: against
confidence: moderate
null: not-ruled-out
why: With 6 seeds each at synthetic share 0.1, the label-only control (real signal, synthetic covariate labels) gained as much on the paired-end hold-out as the shaped anchored set (+0.032, CI +0.019 to +0.043, 14/14, vs +0.028), the shaped set did not differ from it on the hold-out (-0.009, CI -0.025 to +0.011) and was slightly worse on sparse validation (-0.004, CI -0.017 to 0.000), so the gain comes from relabelled rows, not from synthetic shape; fast loop, 14 targets.
vs_expect: Expected the shaped synthetic set to beat its label-only control on the hold-out; it did not (-0.009, CI includes 0), while label-only passed both selectors (val -0.003, CI -0.009 to +0.002).
evidence: results/t412_share01_control/paired_holdout_vs_anchored_labelonly.txt, results/t412_share01_control/paired_val_vs_anchored_labelonly.txt, results/t412_share01_control/paired_holdout_vs_original_aug.txt
created: "2026-12-10T05:20:11"
updated: "2026-12-10T05:20:11"
---

# f444 — With 6 seeds each at synthetic share 0.1, the label-only control (real…

Parent:: [[h112_under_the_eic_fair_protocol_targets_pred]]
