---
id: q105
type: question
schema: 3
title: Where should cross-cell-type context, the same assay in other training cell types at the same position, join miniCANDI (early, intermediate or late fusion), and does it raise imputation on sparse-input cells?
parent: q72
created: "2026-12-08T14:34:17"
updated: "2026-12-08T14:34:17"
---

# q105 — Where should cross-cell-type context, the same assay in other training cell types at the same position, join miniCANDI (early, intermediate or late fusion), and does it raise imputation on sparse-input cells?

Parent:: [[q72_which_architecture_and_which_data_versio]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this asks, and what would settle it)_

## Question

Where should cross-cell-type context, the same assay in other training cell types at the same position, join miniCANDI (early, intermediate or late fusion), and does it raise imputation on sparse-input cells?

## Bears on

names the architecture change for the scaled miniCANDI if any fusion point lifts sparse-set gwcorr without dense harm; the sparse-input test found 9 of 43 histone targets fall by more than 0.05 when inputs are thinned

## Protocol

<!-- optional (engine 1.4 / spec 11): the pre-registered rules — endpoints, arms, thresholds,
     scope — fixed BEFORE any run. `crux deck` surfaces this as the pre-registration note. -->
_(optional: the pre-registered rules — endpoints, thresholds, scope — locked before any run)_

<!-- crux:ledger:start -->
**3 children** · open 1, leaning 2, settled 0, parked 0

- `h120` [[h120_late_fusion_a_chromimpute_like_ridge_reg|Late fusion: a ChromImpute-like ridge regression that stacks miniCANDI's prediction with the same assay in nearest training cells raises sparse-set gwcorr over miniCANDI alone]] — *leaning · moderate*
- `h121` [[h121_early_fusion_an_attention_over_the_same_|Early fusion: an attention over the same assay in K=8 training cells, replacing the Average input channel and fine-tuned from t401, raises sparse-set gwcorr over a matched fine-tune with no cross-cell input]] — *leaning · weak*
- `h122` [[h122_intermediate_fusion_cross_attention_from|Intermediate fusion: cross-attention from the U-Net bottleneck or decoder features to the same assay in K=8 training cells, fine-tuned from t401 behind a zero gate, raises sparse-set gwcorr over the matched control and over early fusion]] — *open*
<!-- crux:ledger:end -->
