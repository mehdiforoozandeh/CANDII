---
id: f429
type: finding
schema: 3
title: "The clamp almost never fires on peaks: median share of truth top-1% bins…"
parent: h105
direction: against
confidence: strong
why: "The clamp almost never fires on peaks: median share of truth top-1% bins clipped is 1.3e-5 (G1 needs 0.10). Where it fires (27 targets), clipped peaks are over-predicted relative to unclipped ones (delta +0.30 [0.004, 0.49]), the opposite sign of G2"
vs_expect: G1 fail by four orders of magnitude; G2 fail with the opposite sign
evidence: results/t406/clamp/clamp_summary.tsv
created: "2026-12-09T08:31:56"
updated: "2026-12-09T08:31:56"
---

# f429 — The clamp almost never fires on peaks: median share of truth top-1% bins…

Parent:: [[h105_the_input_clamp_at_pearson_residual_30_h]]
