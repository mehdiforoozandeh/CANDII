---
id: h105
type: idea
schema: 3
title: The input clamp at Pearson residual 30 hides peak heights and makes the model under-predict the tallest truth bins
parent: q97
rule: 
measurement: clamp_diag.py, z from CountTransform(pearson) of the t401 seed-0 checkpoint, fair prediction
replicates: n = 43 targets, one seed
created: "2026-12-09T08:31:56"
updated: "2026-12-09T08:31:56"
---

# h105 — The input clamp at Pearson residual 30 hides peak heights and makes the model under-predict the tallest truth bins

Parent:: [[q97_why_does_minicandi_s_predicted_p_value_t]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

On the 43 sparse validation targets: (G1) in the median target at least 10% of truth top-1% bins are clipped in a kept input; (G2) predicted/true ratio is lower in clipped than unclipped top-1% bins (interval below 0)

## Null
selection: clipped bins are just the tallest bins, so any ratio gap reflects peak height, not the clamp

## Problem Statement

_(why this is worth testing)_

## Bears on

If yes, an extra log1p input channel is a fair fix for flattened peaks; if no, the input clamp is ruled out as a cause of the blind gap

## Idea / Hypothesis

The input clamp at Pearson residual 30 hides peak heights and makes the model under-predict the tallest truth bins

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h105/ and link at least the report:
     - [Report](results/h105/report.md)   - results/h105/curve.png -->
_(none yet)_
