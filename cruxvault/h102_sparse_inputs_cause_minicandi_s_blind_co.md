---
id: h102
type: idea
schema: 3
title: Sparse inputs cause miniCANDI's blind correlation gap
parent: q97
rule: 
measurement: 
replicates: 
created: "2026-12-07T13:45:25"
updated: "2026-12-07T13:45:25"
---

# h102 — Sparse inputs cause miniCANDI's blind correlation gap

Parent:: [[q97_why_does_minicandi_s_predicted_p_value_t]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

On the 45 validation targets re-predicted with inputs thinned to the blind profile, median gwcorr falls from 0.599 by at least 0.08 and the gap to the best round-1 entry opens to at least half of the blind gap (0.055)

## Null
chance: thinned-input gwcorr is within the paired-bootstrap interval of the dense-input gwcorr

## Problem Statement

_(why this is worth testing)_

## Bears on

If true, the fix must give the model information beyond the target cell's own sparse inputs; if false, the gap lies in the blind targets themselves

## Idea / Hypothesis

Sparse inputs cause miniCANDI's blind correlation gap

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h102/ and link at least the report:
     - [Report](results/h102/report.md)   - results/h102/curve.png -->
_(none yet)_
