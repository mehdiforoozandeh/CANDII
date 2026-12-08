---
id: h110
type: idea
schema: 3
title: "Adding synthetic tracks that carry the blind sequencing setup (100 bp, paired-end, Snyder lab, platform OBI:0002049) in every assay class, with covariate effects measured on real EIC views, makes miniCANDI's validation prediction robust to that setup"
parent: q103
rule: 
measurement: 
replicates: 
created: "2026-12-08T15:25:55"
updated: "2026-12-08T15:25:55"
---

# h110 — Adding synthetic tracks that carry the blind sequencing setup (100 bp, paired-end, Snyder lab, platform OBI:0002049) in every assay class, with covariate effects measured on real EIC views, makes miniCANDI's validation prediction robust to that setup

Parent:: [[q103_can_synthetic_training_data_generated_fr]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

On the fast-loop sparse validation set (chr1, chr8, chr21), the median paired drop in r_mu_obs from the original target setup to the blind setup is at least 50% smaller for the original+augmented+synthetic model than for the original+augmented model, and median r_mu_obs at the original setup falls by at most 0.01

## Null
chance: the 95% bootstrap interval of the paired difference in drop between the two models includes 0

## Problem Statement

_(why this is worth testing)_

## Bears on

If supported, synthetic data reaches the blind setup that augmented views cannot, so it is a candidate fix for the blind gap; if refuted, the decoder does not learn covariate effects from synthetic rows and the generator or the conditioning must change

## Idea / Hypothesis

Adding synthetic tracks that carry the blind sequencing setup (100 bp, paired-end, Snyder lab, platform OBI:0002049) in every assay class, with covariate effects measured on real EIC views, makes miniCANDI's validation prediction robust to that setup

## Verifiables

<!-- optional (spec 19): checks that inform the closure judgment; they do not compute it. -->
_(optional: falsifiable checks, added when they can be defined — they inform the closure judgment, they do not compute it)_

## Planned Intervention

_(how this hypothesis will be tested)_

## Run Links

_(none yet)_

## Artifacts

<!-- what the run produced. Keep files under results/h110/ and link at least the report:
     - [Report](results/h110/report.md)   - results/h110/curve.png -->
_(none yet)_
