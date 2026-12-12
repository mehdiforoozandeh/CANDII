---
id: f416
type: finding
schema: 3
title: Nothing bounds mu (blind mu max 203-476, MU_MAX 1e6) and with the target's…
parent: h98
direction: against
confidence: moderate
why: Nothing bounds mu (blind mu max 203-476, MU_MAX 1e6) and with the target's other view as input the model reaches the replicate ceiling (top-bin fold 104 against 116); the blind peaks are low because in imputation the predicted top-bin fold stays at the training targets' fold (37-50) while blind truth is 2-4 times sharper (151-344); only 3 training probes on chr21 and the Average log1p path and GroupNorm untested
vs_expect: top 0.1 % ratio was 0.48-0.53 (below 0.6) but the replicate ceiling there is 0.65-0.90; the only hard bound is the input clip at |z|=30, not mu
evidence: results/t390/blind_diag/cause/high_count_compression.md
created: "2026-12-02T12:37:37"
updated: "2026-12-02T12:37:37"
---

# f416 — Nothing bounds mu (blind mu max 203-476, MU_MAX 1e6) and with the target's…

Parent:: [[h98_the_training_objective_and_target_handli]]
