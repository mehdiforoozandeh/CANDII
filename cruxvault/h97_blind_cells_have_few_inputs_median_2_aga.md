---
id: h97
type: idea
schema: 3
title: Blind cells have few inputs (median 2, against 11 on validation), and with sparse inputs the model shrinks its output toward a low prior instead of following the Average input
parent: q94
rule: 
measurement: 
replicates: 
created: "2026-12-02T11:52:30"
updated: "2026-12-02T11:52:30"
---

# h97 — Blind cells have few inputs (median 2, against 11 on validation), and with sparse inputs the model shrinks its output toward a low prior instead of following the Average input

Parent:: [[q94_which_part_of_minicandi_s_training_or_ar]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

On validation cells thinned to 2 inputs, the predicted total drops by at least 20 % and the top 1 % bins by at least 2 times against the full-input prediction; with the Average input removed, the output scale does not change

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

If it holds, the fix is input-dropout training that teaches the model to carry the Average's scale when other inputs are missing

## Idea / Hypothesis

Blind cells have few inputs (median 2, against 11 on validation), and with sparse inputs the model shrinks its output toward a low prior instead of following the Average input

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h97/ and link at least the report:
     - [Report](results/h97/report.md)   - results/h97/curve.png -->
_(none yet)_
