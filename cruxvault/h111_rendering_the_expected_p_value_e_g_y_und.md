---
id: h111
type: idea
schema: 3
title: Rendering the expected p-value E[g(Y)] under the model's predicted NB, instead of g(mu), improves the EIC blind position without a tuned parameter
parent: q97
rule: 
measurement: 
replicates: 
created: "2026-12-11T02:35:54"
updated: "2026-12-11T02:35:54"
---

# h111 — Rendering the expected p-value E[g(Y)] under the model's predicted NB, instead of g(mu), improves the EIC blind position without a tuned parameter

Parent:: [[q97_why_does_minicandi_s_predicted_p_value_t]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

validation paired-end fold passes the recipe gate with mse1obs not worse; blind position improves on at least one of MOESM2 and MOESM4 vs 11 and 9 and gets worse on neither

## Null
chance: a rank change within bootstrap noise, because E[g(Y)] is close to g(mu) when the Jensen gap is small

## Problem Statement

_(why this is worth testing)_

## Bears on

the remaining gap is level (background squared errors rank about 20); a posterior-mean render is the squared-error-optimal fix

## Idea / Hypothesis

Rendering the expected p-value E[g(Y)] under the model's predicted NB, instead of g(mu), improves the EIC blind position without a tuned parameter

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h111/ and link at least the report:
     - [Report](results/h111/report.md)   - results/h111/curve.png -->
_(none yet)_
