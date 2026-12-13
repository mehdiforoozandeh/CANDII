---
id: f425
type: finding
schema: 3
title: On 43 validation targets thinned to the blind input profile, the median…
parent: h102
direction: against
confidence: moderate
why: On 43 validation targets thinned to the blind input profile, the median per-target change in gwcorr was -0.003 [-0.009, +0.001] (paired bootstrap, 10,000 resamples); the interval includes 0, the pre-set refute rule. The thinned median, 0.556, stays far above the blind 0.357. A tail of 9 of 43 targets fell by more than 0.05, all histone targets, so sparse inputs explain a minority of targets, not the blind gap. Moderate, not strong, because of that tail (mean change -0.033).
vs_expect: expected a fall of at least 0.08; the median change was -0.003
evidence: results/t406/sparse/sparse_summary_val.tsv
created: "2026-12-08T06:12:07"
updated: "2026-12-08T06:12:07"
---

# f425 — On 43 validation targets thinned to the blind input profile, the median…

Parent:: [[h102_sparse_inputs_cause_minicandi_s_blind_co]]
