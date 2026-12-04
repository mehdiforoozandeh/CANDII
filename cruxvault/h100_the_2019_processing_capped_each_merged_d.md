---
id: h100
type: idea
schema: 3
title: The 2019 processing capped each merged dataset at 50 million reads; our blind store keeps every read (118-357 M), so our peaks run 2-6 times high, and capping at 50 M closes most of the gap
parent: q96
rule: 
measurement: 
replicates: 
created: "2026-12-04T03:43:38"
updated: "2026-12-04T03:43:38"
---

# h100 — The 2019 processing capped each merged dataset at 50 million reads; our blind store keeps every read (118-357 M), so our peaks run 2-6 times high, and capping at 50 M closes most of the gap

Parent:: [[q96_why_do_our_observed_blind_reads_scored_a]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

on the 3 probe experiments, nMSE vs the 2019 truth falls from 8.2-19 to below 1, and each moves to the top 3 of 26 on the original-truth board

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

if it holds, the fix is a public-source depth cap applied to all 51 blind rows

## Idea / Hypothesis

The 2019 processing capped each merged dataset at 50 million reads; our blind store keeps every read (118-357 M), so our peaks run 2-6 times high, and capping at 50 M closes most of the gap

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h100/ and link at least the report:
     - [Report](results/h100/report.md)   - results/h100/curve.png -->
_(none yet)_
