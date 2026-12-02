---
id: h94
type: idea
schema: 3
title: A per-assay affine ensemble of miniCANDI with the training Average adds little, because miniCANDI already reads the Average as an input
parent: q90
rule: 
measurement: 
replicates: 
created: "2026-12-01T22:01:24"
updated: "2026-12-01T22:01:24"
---

# h94 — A per-assay affine ensemble of miniCANDI with the training Average adds little, because miniCANDI already reads the Average as an input

Parent:: [[q90_can_a_count_space_model_like_minicandi_b]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

Leave-one-experiment-out on validation, the ensemble's nMSE is within 0.05 of miniCANDI alone on most assays

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

If it holds, the Average-ensemble route that took old CANDI from 14th to 1st on blind will not carry over to miniCANDI, and the board gain must come from the model

## Idea / Hypothesis

A per-assay affine ensemble of miniCANDI with the training Average adds little, because miniCANDI already reads the Average as an input

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h94/ and link at least the report:
     - [Report](results/h94/report.md)   - results/h94/curve.png -->
_(none yet)_
