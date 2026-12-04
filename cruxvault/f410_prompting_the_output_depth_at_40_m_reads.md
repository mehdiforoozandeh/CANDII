---
id: f410
type: finding
schema: 3
title: Prompting the output depth at 40 M reads and thinning every input to 40 M…
parent: h93
direction: against
confidence: moderate
why: Prompting the output depth at 40 M reads and thinning every input to 40 M reads only rescaled the predicted mean (sum ratio equal to the depth factor, top-quantile ratio 0.83-1.03, Pearson with observed counts unchanged) on 4 chr21 targets of one cell; run type and read length were not varied
vs_expect: "not met: Pearson did not rise (0.706-0.796 vs 0.707-0.819)"
evidence: results/t390/blind_diag/BLIND_DIAG.md
created: "2026-12-01T22:00:43"
updated: "2026-12-01T22:00:43"
---

# f410 — Prompting the output depth at 40 M reads and thinning every input to 40 M…

Parent:: [[h93_on_the_blind_cells_minicandi_s_predicted]]
