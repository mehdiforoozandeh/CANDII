---
id: h122
type: idea
schema: 3
title: "Intermediate fusion: cross-attention from the U-Net bottleneck or decoder features to the same assay in K=8 training cells, fine-tuned from t401 behind a zero gate, raises sparse-set gwcorr over the matched control and over early fusion"
parent: q105
rule: 
measurement: 
replicates: 
created: "2026-12-08T14:34:27"
updated: "2026-12-08T14:34:27"
---

# h122 — Intermediate fusion: cross-attention from the U-Net bottleneck or decoder features to the same assay in K=8 training cells, fine-tuned from t401 behind a zero gate, raises sparse-set gwcorr over the matched control and over early fusion

Parent:: [[q105_where_should_cross_cell_type_context_the]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

median per-target gwcorr on the eic_v1_3_1 sparse set rises over the matched control fine-tune, paired-bootstrap 95% interval above 0, and over early fusion on the 9 histone targets that lost more than 0.05 when thinned; dense-set median change interval includes or exceeds 0

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

says whether position-specific selection of cells from trunk features adds over input-side context, which decides the fusion point

## Idea / Hypothesis

Intermediate fusion: cross-attention from the U-Net bottleneck or decoder features to the same assay in K=8 training cells, fine-tuned from t401 behind a zero gate, raises sparse-set gwcorr over the matched control and over early fusion

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h122/ and link at least the report:
     - [Report](results/h122/report.md)   - results/h122/curve.png -->
_(none yet)_
