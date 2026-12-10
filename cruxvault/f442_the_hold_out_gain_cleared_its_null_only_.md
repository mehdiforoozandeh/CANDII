---
id: f442
type: finding
schema: 3
title: The hold-out gain cleared its null only for the anchored set, validation…
parent: h112
direction: mixed
confidence: weak
null: ruled-out
why: The hold-out gain cleared its null only for the anchored set, validation fell past the allowed 0.01, and the anchored label-only control (same placement, shape draws zeroed) gave +0.023 with a CI over 0 and did not differ from the shaped set (+0.013, CI -0.022 to +0.027), so the gain is not shown to come from setup-spanning synthetic shape; fast loop, 3 seeds, 14 targets.
vs_expect: Anchored synthetic mixed into original+augmented raised paired-end hold-out r_mu_obs (fair setup) by +0.032 median per target (95% CI +0.014 to +0.045, 12/14 targets), meeting the +0.02 bar, but lowered sparse validation r by 0.014 (CI -0.024 to -0.004), missing the at-most-0.01 bar; unanchored synthetic gave +0.020 (CI includes 0).
evidence: results/t412_ablation1/paired_holdout_vs_original_aug.txt, results/t412_ablation1/paired_val_vs_original_aug.txt, results/t412_ablation1/paired_holdout_vs_anchored_labelonly.txt
created: "2026-12-09T17:59:18"
updated: "2026-12-09T17:59:18"
---

# f442 — The hold-out gain cleared its null only for the anchored set, validation…

Parent:: [[h112_under_the_eic_fair_protocol_targets_pred]]
