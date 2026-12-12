---
id: f438
type: finding
schema: 3
title: Validation does not share the blind set's depth gap. Validation targets are…
parent: q97
confidence: moderate
evidence: results/t406/valdepth/REPORT.md
created: "2026-12-10T13:54:42"
updated: "2026-12-10T13:54:42"
---

# f438 — Validation does not share the blind set's depth gap. Validation targets are…

Parent:: [[q97_why_does_minicandi_s_predicted_p_value_t]]

## Answer

Validation does not share the blind set's depth gap. Validation targets are mostly single-end at median 43.6 M reads; all 51 blind targets are paired-end at median 213.5 M (4.9x), so the fair 50 M setting is 2.09 log2 units off on blind vs 0.72 on validation. The fair entry places 2/11 on validation and beats the Average on gwcorr by +0.02 on all three boards, but its top-1% height error vs the Average goes from 0.965 (val) to 1.071 [1.043,1.090] (MOESM2) and 1.112 [1.053,1.151] (MOESM4); the blind truth has heavier peaks (median max 617 vs 116).
