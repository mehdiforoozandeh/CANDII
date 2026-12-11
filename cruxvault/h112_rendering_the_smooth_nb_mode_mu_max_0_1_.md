---
id: h112
type: idea
schema: 3
title: Rendering the smooth NB mode mu*max(0,1-1/n) in place of mu lowers the background level while sparing peaks, improving raw R^2 without losing gwcorr on validation
parent: q97
rule: 
measurement: 
replicates: 
created: "2026-12-11T11:46:43"
updated: "2026-12-11T11:46:43"
---

# h112 — Rendering the smooth NB mode mu*max(0,1-1/n) in place of mu lowers the background level while sparing peaks, improving raw R^2 without losing gwcorr on validation

Parent:: [[q90_can_a_count_space_model_like_minicandi_b]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

PE-fold raw R^2 gain CI above 0, median gwcorr difference lower bound >= -0.005, mse1obs not higher; sparse set not worse (expectedp gate 2)

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

a pass would justify one blind score of a level fix that keeps peaks, the combination the flat shrink missed

## Idea / Hypothesis

Rendering the smooth NB mode mu*max(0,1-1/n) in place of mu lowers the background level while sparing peaks, improving raw R^2 without losing gwcorr on validation

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h112/ and link at least the report:
     - [Report](results/h112/report.md)   - results/h112/curve.png -->
_(none yet)_
