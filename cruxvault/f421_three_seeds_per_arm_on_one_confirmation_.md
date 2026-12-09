---
id: f421
type: finding
schema: 3
title: Three seeds per arm on one confirmation set, with no blind scoring, so the…
parent: q98
confidence: moderate
why: Three seeds per arm on one confirmation set, with no blind scoring, so the noise floor is itself uncertain; the three gains are consistent with the head fixing the count scale.
evidence: results/t408/DELIVERABLE.md, results/t408/summary.json
created: "2026-12-08T22:32:05"
updated: "2026-12-08T22:32:05"
---

# f421 — Three seeds per arm on one confirmation set, with no blind scoring, so the…

Parent:: [[q98_how_much_does_max_s_measurement_model_he]]

## Answer

Max's measurement-model head, trained on the same U-Net, recipe and data as miniCANDI (3 seeds each, 256-region confirmation set), moves three metrics beyond 2x the seed SD, all in its favour: imputation count CRPS scale error -78% (0.082 to 0.018; the oracle-scaled part does not move), correction depth-law error -36% (0.195 to 0.124), and calibration predicted-over-replicate variance 4.24 to 2.36 (less over-wide, still at least 1). No headline imputation metric moves, and no metric gets worse.
