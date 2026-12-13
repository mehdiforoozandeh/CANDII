---
id: q94
type: question
schema: 3
title: Which part of miniCANDI's training or architecture keeps its blind predictions below the observed value scale (background at 0.58 of the observed total, peaks 3-10 times low), when the Average it takes as input already carries values that place 1st on the original-truth board?
parent: q90
created: "2026-12-02T11:52:21"
updated: "2026-12-02T11:52:21"
---

# q94 — Which part of miniCANDI's training or architecture keeps its blind predictions below the observed value scale (background at 0.58 of the observed total, peaks 3-10 times low), when the Average it takes as input already carries values that place 1st on the original-truth board?

Parent:: [[q90_can_a_count_space_model_like_minicandi_b]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this asks, and what would settle it)_

## Question

Which part of miniCANDI's training or architecture keeps its blind predictions below the observed value scale (background at 0.58 of the observed total, peaks 3-10 times low), when the Average it takes as input already carries values that place 1st on the original-truth board?

## Bears on

The PI will not finalize miniCANDI until it is best on both the original-truth and the normalized board without a post-hoc map; finding the cause names the training or architecture change to make

## Protocol

<!-- optional (engine 1.4 / spec 11): the pre-registered rules — endpoints, arms, thresholds,
     scope — fixed BEFORE any run. `crux deck` surfaces this as the pre-registration note. -->
_(optional: the pre-registered rules — endpoints, thresholds, scope — locked before any run)_

<!-- crux:ledger:start -->
**4 children** · open 0, leaning 3, settled 1, parked 0 · 1 finding(s) on this question

- `h96` [[h96_the_output_side_covariates_of_the_blind_|The output-side covariates of the blind targets (paired-end 100 bp, about 214 M reads) lie outside the training targets' covariate range, and the FiLM depth and run-type conditioning does not extrapolate, so the predicted scale is wrong]] — *leaning · moderate*
- `h97` [[h97_blind_cells_have_few_inputs_median_2_aga|Blind cells have few inputs (median 2, against 11 on validation), and with sparse inputs the model shrinks its output toward a low prior instead of following the Average input]] — *settled · strong*
- `h98` [[h98_the_training_objective_and_target_handli|The training objective and target handling compress high counts: the NB mean head and the per-track scale factor s learn a saturating map, so peaks above the training count range are under-predicted on any target, not only blind]] — *leaning · moderate*
- `h99` [[h99_anchoring_minicandi_s_nb_mean_on_the_ave|Anchoring miniCANDI's NB mean on the Average track (the network predicts a per-bin log factor on top of the Average, with Average dropout in training), trained on extension-based counts, removes both blind failures: the count scale for 100 bp targets and the flattened peaks]] — *leaning · moderate*
- `f419` finding (moderate) [[f419_two_causes_both_in_the_model_1_scale_rea|Two causes, both in the model: (1) scale: read length is outside the size…]]
<!-- crux:ledger:end -->
