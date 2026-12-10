---
id: f443
type: finding
schema: 3
title: The ratio clears 0.7 in all 3 seeds, but the bin-shuffled synthetic capacity…
parent: h111
direction: supports
confidence: weak
null: not-ruled-out
why: The ratio clears 0.7 in all 3 seeds, but the bin-shuffled synthetic capacity control has not run, which caps the finding at weak; the synthetic-only model is far worse on the hold-out (-0.068 median per target) and on correction (-0.06).
vs_expect: Synthetic-only model reached 0.597 median validation r_mu_obs at the original setup against 0.707 for original-only (ratio 0.84, bar 0.7); at the fair setup 0.597 vs 0.653.
evidence: results/t412_ablation1/arm_summary.txt, results/t412_ablation1/runs.tsv
created: "2026-12-09T17:59:19"
updated: "2026-12-09T17:59:19"
---

# f443 — The ratio clears 0.7 in all 3 seeds, but the bin-shuffled synthetic capacity…

Parent:: [[h111_a_minicandi_trained_only_on_fully_synthe]]
