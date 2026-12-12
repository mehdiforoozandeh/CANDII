---
id: h92
type: idea
schema: 3
title: The blind board gap comes from converting predictions at the paired-end blind rows' full read depth, while the 2019 truth was made at about 30 M read pairs, so the 20 M read cap undershoots on paired-end rows
parent: q90
rule: 
measurement: 
replicates: 
created: "2026-12-01T18:19:27"
updated: "2026-12-01T18:19:27"
---

# h92 — The blind board gap comes from converting predictions at the paired-end blind rows' full read depth, while the 2019 truth was made at about 30 M read pairs, so the 20 M read cap undershoots on paired-end rows

Parent:: [[q90_can_a_count_space_model_like_minicandi_b]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

The blind targets' own observed reads, thinned, match the 2019 truth best near 60 M reads (30 M pairs), with nMSE well below their full-depth nMSE

## Null

<!-- optional (spec 19): the null hypothesis — the most parsimonious alternative explanation
     under which this result appears although the claim is false. One line, naming a family.
     A finding records whether it was ruled out; a null NOT ruled out caps confidence at weak. -->
_(optional: one line naming the null hypothesis — a family from capacity, chance, leakage, selection, normalization, instrumentation)_

## Problem Statement

_(why this is worth testing)_

## Bears on

If it holds, part of the 1-of-11 vs 17-of-26 gap is a scoring-pipeline fault that a fragment-based depth rule fixes without new predictions

## Idea / Hypothesis

The blind board gap comes from converting predictions at the paired-end blind rows' full read depth, while the 2019 truth was made at about 30 M read pairs, so the 20 M read cap undershoots on paired-end rows

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h92/ and link at least the report:
     - [Report](results/h92/report.md)   - results/h92/curve.png -->
_(none yet)_
