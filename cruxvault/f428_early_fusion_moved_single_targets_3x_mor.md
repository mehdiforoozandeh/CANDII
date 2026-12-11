---
id: f428
type: finding
schema: 3
title: Early fusion moved single targets 3x more than seed noise but its sparse…
parent: h105
direction: against
confidence: weak
null: not-ruled-out
why: Early fusion moved single targets 3x more than seed noise but its sparse median gain stayed inside an interval that included 0 under both pools; weak because it is one seed on three chromosomes
vs_expect: expected a sparse interval above 0; empirical +0.0012 (-0.0075 to +0.0061), ontology +0.0034 (-0.0025 to +0.0096); dense ontology +0.0035 (+0.0004 to +0.0090), dense empirical -0.0003 (-0.0019 to +0.0027); seed floor -0.0018
evidence: results/t409/RESULTS.md, results/t409/compare/early_emp_sparse.tsv, results/t409/compare/early_onto_sparse.tsv, results/t409/compare/early_onto_dense.tsv, results/t409/compare/control_s1_sparse.tsv
created: "2026-12-10T18:36:22"
updated: "2026-12-10T18:36:22"
---

# f428 — Early fusion moved single targets 3x more than seed noise but its sparse…

Parent:: [[h105_early_fusion_an_attention_over_the_same_]]
