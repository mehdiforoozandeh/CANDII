---
id: f443
type: finding
schema: 3
title: "Pre-registered validation gate failed on gwcorr: PE-fold median gwcorr diff…"
parent: h112
direction: against
confidence: strong
null: ruled-out
why: "Pre-registered validation gate failed on gwcorr: PE-fold median gwcorr diff -0.045 [-0.085,-0.015], sparse -0.028 [-0.047,-0.014]; the shrink (1-1/n) is not smaller at peaks (median n 2.68 at peaks vs 4.26 background; mean shrink 0.63 vs 0.62), so the mode acts like a flat shrink, lowers r (sparse 0.546->0.524) and collapses s (0.54->0.23)"
vs_expect: "missed: raw R^2 rose on the fold (+0.857 [+0.173,+1.730]) but gwcorr fell beyond the -0.005 floor"
evidence: results/t406/moderender/val_summary.tsv
created: "2026-12-11T11:47:03"
updated: "2026-12-11T11:47:03"
---

# f443 — Pre-registered validation gate failed on gwcorr: PE-fold median gwcorr diff…

Parent:: [[h112_rendering_the_smooth_nb_mode_mu_max_0_1_]]
