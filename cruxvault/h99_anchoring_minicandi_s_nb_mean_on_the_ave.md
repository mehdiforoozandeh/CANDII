---
id: h99
type: idea
schema: 3
title: "Anchoring miniCANDI's NB mean on the Average track (the network predicts a per-bin log factor on top of the Average, with Average dropout in training), trained on extension-based counts, removes both blind failures: the count scale for 100 bp targets and the flattened peaks"
parent: q94
rule: 
measurement: 
replicates: 
created: "2026-12-02T14:25:16"
updated: "2026-12-02T14:25:16"
---

# h99 — Anchoring miniCANDI's NB mean on the Average track (the network predicts a per-bin log factor on top of the Average, with Average dropout in training), trained on extension-based counts, removes both blind failures: the count scale for 100 bp targets and the flattened peaks

Parent:: [[q94_which_part_of_minicandi_s_training_or_ar]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

Against the plain extension-count retrain at 1 seed: validation imputation within its seed range; on blind, log slope of prediction on Average at least 0.9 (now 0.59), predicted/observed total 0.8-1.25 (now 0.59), top 1 % predicted/observed at least 0.5 (now 0.2-0.3), and position 5 of 26 or better on both the original-truth and the normalized board

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

If it holds, miniCANDI becomes best or near best on both boards without a post-hoc map, which is the PI's bar for finalizing it

## Idea / Hypothesis

Anchoring miniCANDI's NB mean on the Average track (the network predicts a per-bin log factor on top of the Average, with Average dropout in training), trained on extension-based counts, removes both blind failures: the count scale for 100 bp targets and the flattened peaks

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h99/ and link at least the report:
     - [Report](results/h99/report.md)   - results/h99/curve.png -->
_(none yet)_
