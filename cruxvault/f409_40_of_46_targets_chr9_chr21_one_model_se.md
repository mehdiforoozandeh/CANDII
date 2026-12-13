---
id: f409
type: finding
schema: 3
title: 40 of 46 targets, chr9 + chr21, one model seed; the model part is not yet…
parent: q90
confidence: moderate
why: 40 of 46 targets, chr9 + chr21, one model seed; the model part is not yet tested by re-prediction
evidence: results/t390/blind_diag/BLIND_DIAG.md
exploratory: true
created: "2026-12-01T18:19:37"
updated: "2026-12-01T18:19:37"
---

# f409 — 40 of 46 targets, chr9 + chr21, one model seed; the model part is not yet…

Parent:: [[q90_can_a_count_space_model_like_minicandi_b]]

## Answer

The blind board gap has two parts: the count-to-p-value conversion ran at the paired-end rows' full depth (about 3.5x the 2019 truth's), and miniCANDI's predicted values on blind cells are weak (Pearson 0.39 vs the observed floor 0.82) while its bin order stays the best on the board (gwspear rank 3.0 of 26)
