---
id: h101
type: idea
schema: 3
title: Cross-cell-type context at each position closes the sparse-input gap
parent: q97
rule: 
measurement: 
replicates: 
created: "2026-12-07T13:45:18"
updated: "2026-12-07T13:45:18"
---

# h101 — Cross-cell-type context at each position closes the sparse-input gap

Parent:: [[q97_why_does_minicandi_s_predicted_p_value_t]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

An eDICE-like attention, or a ChromImpute-like regression, over other assays of the target cell and the same assay in training cell types raises sparse-input validation median gwcorr above the plain retrain's, with a paired-bootstrap interval above 0

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

Names the model-side fix if sparse inputs are the cause; CANDI has never read other cell types at a position, only the training-set per-position Average

## Idea / Hypothesis

Cross-cell-type context at each position closes the sparse-input gap

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h101/ and link at least the report:
     - [Report](results/h101/report.md)   - results/h101/curve.png -->
_(none yet)_
