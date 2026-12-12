---
id: f417
type: finding
schema: 3
title: Depth is linear by design and not the cause (total/depth 0.99-1.18 over a…
parent: h96
direction: mixed
confidence: moderate
why: "Depth is linear by design and not the cause (total/depth 0.99-1.18 over a 64x sweep, peaks reach 475-2,896); read length is: 100 bp histone targets are 9 of 1,763 training rows, the model gives 1.14x the 36 bp counts per read against 2.06x observed, and correcting that moves the blind total ratio from 0.59 to about 1.06; but the narrow-mark peaks stay 2-5x low under every prompt, so read length explains the background, not the peaks"
vs_expect: total fell to 0.57-0.81 of expectation as expected, but through read length, not depth; peaks did grow with depth beyond 250
evidence: results/t390/blind_diag/cause/output_covariates.md
created: "2026-12-02T12:53:59"
updated: "2026-12-02T12:53:59"
---

# f417 — Depth is linear by design and not the cause (total/depth 0.99-1.18 over a…

Parent:: [[h96_the_output_side_covariates_of_the_blind_]]
