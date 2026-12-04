---
id: h98
type: idea
schema: 3
title: "The training objective and target handling compress high counts: the NB mean head and the per-track scale factor s learn a saturating map, so peaks above the training count range are under-predicted on any target, not only blind"
parent: q94
rule: 
measurement: 
replicates: 
created: "2026-12-02T11:52:30"
updated: "2026-12-02T11:52:30"
---

# h98 — The training objective and target handling compress high counts: the NB mean head and the per-track scale factor s learn a saturating map, so peaks above the training count range are under-predicted on any target, not only blind

Parent:: [[q94_which_part_of_minicandi_s_training_or_ar]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

On held-out training or validation targets, mean predicted over observed falls below 0.6 in the top 0.1 % observed bins, and the code shows a scale factor or transform that bounds mu relative to the inputs

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

If it holds, the fix is in the loss, the count transform or the output head

## Idea / Hypothesis

The training objective and target handling compress high counts: the NB mean head and the per-track scale factor s learn a saturating map, so peaks above the training count range are under-predicted on any target, not only blind

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h98/ and link at least the report:
     - [Report](results/h98/report.md)   - results/h98/curve.png -->
_(none yet)_
