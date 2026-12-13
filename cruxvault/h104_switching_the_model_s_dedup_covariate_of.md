---
id: h104
type: idea
schema: 3
title: Switching the model's dedup covariate off makes its decode match paired-end-style no-dedup truth
parent: q97
rule: 
measurement: dedup_pretest.py, two fair-protocol decodes (dedup on/off), chr1, chr8, chr21, t401 seed 0
replicates: n = 42 targets, one seed
created: "2026-12-09T06:55:45"
updated: "2026-12-09T06:55:45"
---

# h104 — Switching the model's dedup covariate off makes its decode match paired-end-style no-dedup truth

Parent:: [[q97_why_does_minicandi_s_predicted_p_value_t]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

On 42 sparse validation targets with a no-dedup view: D1 (r_log gain vs no-dedup counts) interval above 0 and D2 (top-1% mean ratio off/on) at least 1.10

## Null
normalization: dedup off only rescales the whole track, so D2 rises but D1 interval spans 0

## Problem Statement

_(why this is worth testing)_

## Bears on

If yes, the dedup covariate is a fair lever for the paired-end peak-height shift on blind; if no, that shift must come from another route

## Idea / Hypothesis

Switching the model's dedup covariate off makes its decode match paired-end-style no-dedup truth

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h104/ and link at least the report:
     - [Report](results/h104/report.md)   - results/h104/curve.png -->
_(none yet)_
