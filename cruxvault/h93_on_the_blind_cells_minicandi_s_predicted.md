---
id: h93
type: idea
schema: 3
title: On the blind cells, miniCANDI's predicted values are weak because the blind rows lie outside the training range of the depth and run-type covariates (deep paired-end versus mostly single-end near 30 M reads)
parent: q90
rule: 
measurement: 
replicates: 
created: "2026-12-01T18:19:27"
updated: "2026-12-01T18:19:27"
---

# h93 — On the blind cells, miniCANDI's predicted values are weak because the blind rows lie outside the training range of the depth and run-type covariates (deep paired-end versus mostly single-end near 30 M reads)

Parent:: [[q90_can_a_count_space_model_like_minicandi_b]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

Re-predicting the blind targets with in-distribution depth and run-type prompts and inputs thinned to about 30 M fragments raises the prediction's Pearson with the truth from the current median 0.39 toward the observed floor 0.82, and improves the MOESM2 position

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

If it holds, the blind gap needs in-distribution output prompts, thinned inputs, or training with depth augmentation, not a change of the conversion

## Idea / Hypothesis

On the blind cells, miniCANDI's predicted values are weak because the blind rows lie outside the training range of the depth and run-type covariates (deep paired-end versus mostly single-end near 30 M reads)

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h93/ and link at least the report:
     - [Report](results/h93/report.md)   - results/h93/curve.png -->
_(none yet)_
