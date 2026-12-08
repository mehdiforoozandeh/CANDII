---
id: h112
type: idea
schema: 3
title: Under the EIC-fair protocol (targets predicted at their class's training-typical setup), adding synthetic tracks that span many sequencing setups raises miniCANDI's agreement with real targets whose true setup is paired-end 100 bp or Snyder lab
parent: q103
rule: 
measurement: 
replicates: 
created: "2026-12-08T15:33:50"
updated: "2026-12-08T15:33:50"
---

# h112 — Under the EIC-fair protocol (targets predicted at their class's training-typical setup), adding synthetic tracks that span many sequencing setups raises miniCANDI's agreement with real targets whose true setup is paired-end 100 bp or Snyder lab

Parent:: [[q103_can_synthetic_training_data_generated_fr]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this claims, and what would settle it)_

## Expect

On the shifted-setup holdout (narrow-histone paired-end 100 bp and Snyder-lab training tracks, held out of training), median r_mu_obs at the fair setup rises by at least 0.02 for original+augmented+synthetic over original+augmented, while median r_mu_obs on the sparse validation set at the fair setup falls by at most 0.01

## Null
chance: the 95% bootstrap interval over holdout targets of the paired difference includes 0

## Problem Statement

_(why this is worth testing)_

## Bears on

If supported, synthetic data helps exactly where the blind truth is shifted under the protocol the blind board is judged by; if refuted, synthetic data does not help the fair blind score through setup robustness, and its remaining route is cell-type diversity

## Idea / Hypothesis

Under the EIC-fair protocol (targets predicted at their class's training-typical setup), adding synthetic tracks that span many sequencing setups raises miniCANDI's agreement with real targets whose true setup is paired-end 100 bp or Snyder lab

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
