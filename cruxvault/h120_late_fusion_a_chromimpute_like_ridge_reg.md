---
id: h120
type: idea
schema: 3
title: "Late fusion: a ChromImpute-like ridge regression that stacks miniCANDI's prediction with the same assay in nearest training cells raises sparse-set gwcorr over miniCANDI alone"
parent: q105
rule: 
measurement: 
replicates: 
created: "2026-12-08T14:34:26"
updated: "2026-12-08T14:34:26"
---

# h120 — Late fusion: a ChromImpute-like ridge regression that stacks miniCANDI's prediction with the same assay in nearest training cells raises sparse-set gwcorr over miniCANDI alone

Parent:: [[q105_where_should_cross_cell_type_context_the]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

median per-target gwcorr on the 43-target eic_v1_3_1 sparse validation set rises over the t401 seed-0 prediction, paired-bootstrap 95% interval above 0, under both the empirical and the ontology neighbor pool; dense-set median change has an interval that includes or exceeds 0

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

a gain with no retraining shows cross-cell context carries signal miniCANDI misses, and sets the bar the trained fusion arms must beat

## Idea / Hypothesis

Late fusion: a ChromImpute-like ridge regression that stacks miniCANDI's prediction with the same assay in nearest training cells raises sparse-set gwcorr over miniCANDI alone

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h120/ and link at least the report:
     - [Report](results/h120/report.md)   - results/h120/curve.png -->
_(none yet)_
