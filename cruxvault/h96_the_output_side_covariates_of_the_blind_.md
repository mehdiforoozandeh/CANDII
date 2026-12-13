---
id: h96
type: idea
schema: 3
title: The output-side covariates of the blind targets (paired-end 100 bp, about 214 M reads) lie outside the training targets' covariate range, and the FiLM depth and run-type conditioning does not extrapolate, so the predicted scale is wrong
parent: q94
rule: 
measurement: 
replicates: 
created: "2026-12-02T11:52:30"
updated: "2026-12-02T11:52:30"
---

# h96 — The output-side covariates of the blind targets (paired-end 100 bp, about 214 M reads) lie outside the training targets' covariate range, and the FiLM depth and run-type conditioning does not extrapolate, so the predicted scale is wrong

Parent:: [[q94_which_part_of_minicandi_s_training_or_ar]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

On validation experiments re-prompted to blind-like output covariates, the predicted genome total falls to 0.5-0.7 of the depth-scaled expectation and peak height does not grow with depth beyond the training maximum (about 250)

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

If it holds, the fix is training targets or covariate encoding that cover deep paired-end targets

## Idea / Hypothesis

The output-side covariates of the blind targets (paired-end 100 bp, about 214 M reads) lie outside the training targets' covariate range, and the FiLM depth and run-type conditioning does not extrapolate, so the predicted scale is wrong

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h96/ and link at least the report:
     - [Report](results/h96/report.md)   - results/h96/curve.png -->
_(none yet)_
