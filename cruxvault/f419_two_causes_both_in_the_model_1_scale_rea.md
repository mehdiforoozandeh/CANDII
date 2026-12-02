---
id: f419
type: finding
schema: 3
title: "Two causes, both in the model: (1) scale: read length is outside the size…"
parent: q94
confidence: moderate
evidence: results/t390/blind_diag/cause/output_covariates.md
created: "2026-12-02T13:39:22"
updated: "2026-12-02T13:39:22"
---

# f419 — Two causes, both in the model: (1) scale: read length is outside the size…

Parent:: [[q94_which_part_of_minicandi_s_training_or_ar]]

## Answer

Two causes, both in the model: (1) scale: read length is outside the size factor and the Average is a per-read rate of mostly 36 bp tracks, so for 100 bp paired-end targets the model copies the Average's total, about 1.6x low (100 bp counts per read learned at 1.14x vs 2.06x physical); (2) peaks: the Average enters only as log1p through one Linear layer and the NB mean is a Pearson residual around a flat per-track rate, so the model flattens the Average's peaks (log slope 0.59) and keeps training-like peak heights; sparse inputs and high-count clamps are not causes
