---
id: f424
type: finding
schema: 3
title: Every number is a validation median with a paired bootstrap over 43 tracks…
parent: q97
confidence: moderate
why: Every number is a validation median with a paired bootstrap over 43 tracks from one seed; the post-hoc gains are small and the validation-to-blind difference is described, not tested.
evidence: results/t406/DIAGNOSIS.md
exploratory: true
created: "2026-12-07T05:34:10"
updated: "2026-12-07T05:34:10"
---

# f424 — Every number is a validation median with a paired bootstrap over 43 tracks…

Parent:: [[q97_why_does_minicandi_s_predicted_p_value_t]]

## Answer

On validation (43 tracks) miniCANDI's median gwcorr is 0.599, level with the best round-1 entry (0.598) and 0.324 under the floor (0.923). No grid, chromosome or window-edge bug. Most correlation is lost in count prediction (r_mu_obs 0.718, conversion loss 0.071); the prediction is over-smoothed (acf half-width 24 vs 8 bins) with peaks at 0.48 of the truth's height, worst on broad marks (0.412). It beats its Average input (-0.057 [-0.104,-0.021]); a plain blend does not help; the Average does not leak the target. Gate: F1 scale of mu pass (+0.0175 [+0.0071,+0.0254]), F2 blend fail, F3 recalibration pass (oracle +0.0050 [+0.0001,+0.0126]), F4 retrain pass (smoothing clause). Blind, descriptive: blind targets have far fewer inputs (22 of 51 with one).
