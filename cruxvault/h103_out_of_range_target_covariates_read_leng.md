---
id: h103
type: idea
schema: 3
title: Out-of-range target covariates (read length, lab, platform) cause miniCANDI's blind count-prediction gap
parent: q97
rule: 
measurement: 
replicates: 
created: "2026-12-08T14:25:44"
updated: "2026-12-08T14:25:44"
---

# h103 — Out-of-range target covariates (read length, lab, platform) cause miniCANDI's blind count-prediction gap

Parent:: [[q97_why_does_minicandi_s_predicted_p_value_t]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

Re-predicting validation sparse targets with the blind target setup (100 bp paired-end, Snyder lab, platform OBI:0002049) lowers median r_mu_obs by at least 0.10 and gwcorr by at least 0.08; clamping out-of-range covariates to the class training mode recovers to within the paired interval of the original

## Null
chance: the paired median change in gwcorr under the blind setup has a 95% interval that includes 0

## Problem Statement

_(why this is worth testing)_

## Bears on

If supported, the blind gap is a conditioning failure with a cheap output-side fix; if refuted, the gap lies in the blind cells themselves

## Idea / Hypothesis

Out-of-range target covariates (read length, lab, platform) cause miniCANDI's blind count-prediction gap

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h103/ and link at least the report:
     - [Report](results/h103/report.md)   - results/h103/curve.png -->
_(none yet)_
