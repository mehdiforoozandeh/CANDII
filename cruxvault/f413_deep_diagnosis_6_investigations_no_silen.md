---
id: f413
type: finding
schema: 3
title: "Deep diagnosis (6 investigations): no silent error in the scorer, the…"
parent: q90
confidence: moderate
evidence: results/t390/blind_diag/deep/DEEP_DIAG.md
created: "2026-12-02T01:34:14"
updated: "2026-12-02T01:34:14"
---

# f413 — Deep diagnosis (6 investigations): no silent error in the scorer, the…

Parent:: [[q90_can_a_count_space_model_like_minicandi_b]]

## Answer

Deep diagnosis (6 investigations): no silent error in the scorer, the conversion or the inputs. Blind predictions keep the bin order (Spearman 1st on 6 of 8 assays) but the predicted total is 0.58 of observed, so the background is crushed to near zero and peaks are 3-10 times low; blind targets are in a count regime (100 bp PE, ~214 M reads, peaks ~1,000) the model never saw as a target. A held-out monotone map raised broad-mark Pearson 0.044 to 0.230; false loci and few inputs are minor.
