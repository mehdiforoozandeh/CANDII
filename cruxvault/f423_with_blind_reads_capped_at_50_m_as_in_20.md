---
id: f423
type: finding
schema: 3
title: With blind reads capped at 50 M as in 2019, miniCANDI (extension-count…
parent: q90
confidence: moderate
evidence: results/t399/blind_t401_seed0_cap50M/compare.tsv
created: "2026-12-07T02:49:05"
updated: "2026-12-07T02:49:05"
---

# f423 — With blind reads capped at 50 M as in 2019, miniCANDI (extension-count…

Parent:: [[q90_can_a_count_space_model_like_minicandi_b]]

## Answer

With blind reads capped at 50 M as in 2019, miniCANDI (extension-count retrain, seed 0) ranked 17 of 26 on both the original and the normalized truth (mean combined rank 14.5 and 14.6), while the observed-read floor ranked 1 of 26 on both; the cap cut median nMSE (1.51 to 0.94, original truth) but left correlation unchanged (0.36), so the remaining gap is the model's prediction shape.
