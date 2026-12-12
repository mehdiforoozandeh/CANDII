---
id: f452
type: finding
schema: 3
title: The zero-started gate ended at absmax 0.0075 (empirical) and 0.0086…
parent: h122
direction: no-answer-yet
confidence: weak
why: The zero-started gate ended at absmax 0.0075 (empirical) and 0.0086 (ontology) after 5,000 steps, so the intermediate arm stayed equal to the control by construction (median delta 0.0000) and the run cannot test the hypothesis
vs_expect: expected a sparse interval above 0; got 0.0000 under both pools because the arm never activated
evidence: results/t409/RESULTS.md, results/t409/compare/mid_emp_sparse.tsv, results/t409/compare/mid_onto_sparse.tsv
created: "2026-12-10T18:36:22"
updated: "2026-12-10T18:36:22"
---

# f452 — The zero-started gate ended at absmax 0.0075 (empirical) and 0.0086…

Parent:: [[h122_intermediate_fusion_cross_attention_from]]
