---
id: q72
type: question
schema: 3
title: Which architecture and which data version should the scaled miniCANDI use, given that the conv autoencoder, conv + attention and the U-Net tie on the composite?
parent: root
created: "2026-11-18T16:24:40"
updated: "2026-11-18T16:24:40"
---

# q72 — Which architecture and which data version should the scaled miniCANDI use, given that the conv autoencoder, conv + attention and the U-Net tie on the composite?

Parent:: [[candii]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this asks, and what would settle it)_

## Question

PI rulings of 2026-11-17 21:00Z: 'scaling is next session's task; the task for this session is to provide the necessary information and prototype miniCANDI for a more informed and confident scaling in the next session'; the data version: the agent recommends and provides information, the decision is next session. The recommendation and its information are in INSTRUCTIONS/peeling_the_onion/closeout/settled miniCANDI design.md (sections 4 and 5, and 'Decisions that the PI makes in the next session'). It waits on the mix-and-match round, the matched-compute order and rules 2.3 and 2.5.

## Bears on

This is the next session's main task: it turns the settled prototype design into the configuration that is scaled up.

## Protocol

<!-- optional (engine 1.4 / spec 11): the pre-registered rules — endpoints, arms, thresholds,
     scope — fixed BEFORE any run. `crux deck` surfaces this as the pre-registration note. -->
_(optional: the pre-registered rules — endpoints, thresholds, scope — locked before any run)_

<!-- crux:ledger:start -->
**3 children** · open 0, leaning 2, settled 1, parked 0

- `q75` _(Q)_ [[q75_can_one_minicandi_recipe_match_or_beat_t|Can one miniCANDI recipe match or beat the best base model on imputation, correction and calibration at the same time (Pareto dominance over the conv autoencoder, conv + attention and U-Net bases on eic_v1_2)?]] — *settled · strong*
- `q98` _(Q)_ [[q98_how_much_does_max_s_measurement_model_he|How much does Max's measurement-model head (fixed rendering of a depth-free core) change miniCANDI's imputation, correction and calibration when trained on the same recipe and data (eic_v1_3)?]] — *leaning · moderate*
- `q105` _(Q)_ [[q105_where_should_cross_cell_type_context_the|Where should cross-cell-type context, the same assay in other training cell types at the same position, join miniCANDI (early, intermediate or late fusion), and does it raise imputation on sparse-input cells?]] — *leaning · moderate*
<!-- crux:ledger:end -->
