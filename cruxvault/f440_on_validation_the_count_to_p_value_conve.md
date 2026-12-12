---
id: f440
type: finding
schema: 3
title: "On validation the count-to-p-value conversion is not the height bottleneck:…"
parent: q97
confidence: moderate
evidence: results/t406/pconv/REPORT.md
created: "2026-12-10T16:06:29"
updated: "2026-12-10T16:06:29"
---

# f440 — On validation the count-to-p-value conversion is not the height bottleneck:…

Parent:: [[q97_why_does_minicandi_s_predicted_p_value_t]]

## Answer

On validation the count-to-p-value conversion is not the height bottleneck: the oracle ladder puts -0.369 of the gwcorr loss on the predicted treatment and -0.013 on the predicted control, and an observed control does not improve height. At 50 M the predicted spread is 0.547 of the truth's, matching r 0.541 (squared-error optimal); a truth-matched 60 M / own fragment length setting ties it, higher depths hurt. A mixed control (half predicted, half class-average training control) gives a small nmse gain -0.016 [-0.026, -0.007].
