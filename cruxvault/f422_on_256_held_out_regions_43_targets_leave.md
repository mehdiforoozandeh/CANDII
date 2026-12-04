---
id: f422
type: finding
schema: 3
title: On 256 held-out regions (43 targets, leave-one-assay-out), the anchored…
parent: h99
direction: against
confidence: moderate
why: On 256 held-out regions (43 targets, leave-one-assay-out), the anchored model was worse than the plain retrain's 3-seed mean on correction CRPS (0.836 vs 0.807, sd 0.013) and count CRPS oracle-scaled (1.233 vs 1.210, sd 0.011), and closed less of the depth-only gap (2.52 vs 3.05, sd 0.20); 1 anchored seed only.
evidence: results/t399/p256_anchor_vs_3seed.txt
created: "2026-12-04T16:40:01"
updated: "2026-12-04T16:40:01"
---

# f422 — On 256 held-out regions (43 targets, leave-one-assay-out), the anchored…

Parent:: [[h99_anchoring_minicandi_s_nb_mean_on_the_ave]]
