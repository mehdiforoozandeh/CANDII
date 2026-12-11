---
id: q103
type: question
schema: 3
title: Can synthetic training data, generated from biology and covariate priors measured on the EIC training data, make miniCANDI rank first on the EIC blind board?
parent: q90
created: "2026-12-08T15:25:34"
updated: "2026-12-08T15:25:34"
---

# q103 — Can synthetic training data, generated from biology and covariate priors measured on the EIC training data, make miniCANDI rank first on the EIC blind board?

Parent:: [[q90_can_a_count_space_model_like_minicandi_b]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this asks, and what would settle it)_

## Question

Can synthetic training data, generated from biology and covariate priors measured on the EIC training data, make miniCANDI rank first on the EIC blind board?

## Bears on

If yes, the blind gap of a count-space model is closed fairly from priors alone, which answers q90's question of whether miniCANDI can beat the EIC entrants; if no, the remaining levers are architecture and the protocol

## Protocol

<!-- optional (engine 1.4 / spec 11): the pre-registered rules — endpoints, arms, thresholds,
     scope — fixed BEFORE any run. `crux deck` surfaces this as the pre-registration note. -->
_(optional: the pre-registered rules — endpoints, thresholds, scope — locked before any run)_

<!-- crux:ledger:start -->
**4 children** · open 1, leaning 3, settled 0, parked 0 · 1 finding(s) on this question

- `h110` [[h110_adding_synthetic_tracks_that_carry_the_b|Adding synthetic tracks that carry the blind sequencing setup (100 bp, paired-end, Snyder lab, platform OBI:0002049) in every assay class, with covariate effects measured on real EIC views, makes miniCANDI's validation prediction robust to that setup]] — *open*
- `h111` [[h111_a_minicandi_trained_only_on_fully_synthe|A miniCANDI trained only on fully synthetic tracks (no real experiment) transfers to real EIC validation targets]] — *leaning · weak*
- `h112` [[h112_under_the_eic_fair_protocol_targets_pred|Under the EIC-fair protocol (targets predicted at their class's training-typical setup), adding synthetic tracks that span many sequencing setups raises miniCANDI's agreement with real targets whose true setup is paired-end 100 bp or Snyder lab]] — *leaning · moderate*
- `q104` _(Q)_ [[q104_how_do_read_length_run_type_mapping_qual|How do read length, run type, mapping-quality filter, duplicate removal, depth and lab change binned read counts in the EIC training data?]] — *leaning · moderate*
- `f446` finding (weak) [[f446_exploratory_chr21_pilot_3_seeds_4_region|Exploratory chr21 pilot (3 seeds, 4 regions): synthetic data from the…]]
<!-- crux:ledger:end -->
