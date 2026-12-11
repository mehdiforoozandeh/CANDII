---
id: f430
type: finding
schema: 3
title: A paired-end fold of 14 held-out EIC targets, scored on official truth, did…
parent: h103
direction: mixed
confidence: weak
why: "On a paired-end fold of 14 held-out EIC targets (official truth, one seed), the model led the p-value Average by median gwcorr +0.024 [0.001, 0.040]. Its lead is +0.117 on sparse validation and -0.040 on the blind MOESM2 board (0.357 vs 0.397). So the paired-end fold shrinks the lead part of the way to the blind value, but it does not reverse it. Selection: the fold cells and inputs differ from validation, so the shrink is not attributable to read length alone; lab and platform are not separated."
evidence: results/t406/pefold_run/PROXY.md
created: "2026-12-09T15:39:43"
updated: "2026-12-09T15:39:43"
---

# f430 — A paired-end fold of 14 held-out EIC targets, scored on official truth, did…

Parent:: [[h103_out_of_range_target_covariates_read_leng]]
