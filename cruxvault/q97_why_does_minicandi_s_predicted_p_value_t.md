---
id: q97
type: question
schema: 3
title: Why does miniCANDI's predicted p-value track correlate only 0.36 with the EIC blind truth when our observed reads, converted the same way, reach 0.72?
parent: q90
created: "2026-12-07T02:51:11"
updated: "2026-12-07T02:51:11"
---

# q97 — Why does miniCANDI's predicted p-value track correlate only 0.36 with the EIC blind truth when our observed reads, converted the same way, reach 0.72?

Parent:: [[q90_can_a_count_space_model_like_minicandi_b]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this asks, and what would settle it)_

## Question

Why does miniCANDI's predicted p-value track correlate only 0.36 with the EIC blind truth when our observed reads, converted the same way, reach 0.72?

## Bears on

the correlation gap is what keeps miniCANDI at 17 of 26 after the read cap; its cause decides the fix

## Protocol

<!-- optional (engine 1.4 / spec 11): the pre-registered rules — endpoints, arms, thresholds,
     scope — fixed BEFORE any run. `crux deck` surfaces this as the pre-registration note. -->
_(optional: the pre-registered rules — endpoints, thresholds, scope — locked before any run)_

<!-- crux:ledger:start -->
**14 children** · open 1, leaning 8, settled 5, parked 0 · 7 finding(s) on this question

- `h101` [[h101_cross_cell_type_context_at_each_position|Cross-cell-type context at each position closes the sparse-input gap]] — *open*
- `h102` [[h102_sparse_inputs_cause_minicandi_s_blind_co|Sparse inputs cause miniCANDI's blind correlation gap]] — *leaning · moderate*
- `h103` [[h103_out_of_range_target_covariates_read_leng|Out-of-range target covariates (read length, lab, platform) cause miniCANDI's blind count-prediction gap]] — *settled · strong*
- `h104` [[h104_switching_the_model_s_dedup_covariate_of|Switching the model's dedup covariate off makes its decode match paired-end-style no-dedup truth]] — *leaning · moderate*
- `h105` [[h105_the_input_clamp_at_pearson_residual_30_h|The input clamp at Pearson residual 30 hides peak heights and makes the model under-predict the tallest truth bins]] — *settled · strong*
- `h106` [[h106_re_scoring_only_corrections_a_per_class_|Re-scoring-only corrections (a per-class conversion scale, a quantile-normalized entry, a training-fit peak recalibration) raise miniCANDI's median gwcorr over the fair protocol on both validation selectors]] — *leaning · moderate*
- `h107` [[h107_max_s_three_step_eic_recipe_cap_requeste|Max's three-step EIC recipe (cap, requested processing, shrink by validation correlation), fitted on sparse validation, raises miniCANDI's raw R² over the fair protocol without losing correlation]] — *leaning · moderate*
- `h108` [[h108_shrinking_the_fair_protocol_rendering_to|Shrinking the fair-protocol rendering toward its own mean by the mark group's validation correlation raises raw R² without changing correlation]] — *leaning · moderate*
- `h109` [[h109_a_monotone_calibration_curve_per_mark_gr|A monotone calibration curve per mark group, fitted by isotonic regression on validation, raises raw R² over the fair rendering without losing peak error]] — *leaning · moderate*
- `h110` [[h110_rendering_the_fair_blind_predictions_at_|Rendering the fair blind predictions at the organizers' processing (60 M tags, class-typical fragment length, 73 bp window for DNase/ATAC) with a mixed control improves the blind board position]] — *leaning · moderate*
- `h111` [[h111_rendering_the_expected_p_value_e_g_y_und|Rendering the expected p-value E[g(Y)] under the model's predicted NB, instead of g(mu), improves the EIC blind position without a tuned parameter]] — *settled · strong*
- `h112` [[h112_rendering_the_smooth_nb_mode_mu_max_0_1_|Rendering the smooth NB mode mu*max(0,1-1/n) in place of mu lowers the background level while sparing peaks, improving raw R^2 without losing gwcorr on validation]] — *settled · strong*
- `h113` [[h113_the_validation_over_spread_of_the_mean_r|The validation over-spread of the mean render (s > 1) follows weak enrichment in the truth experiment, not the cell type]] — *leaning · moderate*
- `q99` _(Q)_ [[q99_does_our_eic_comparison_use_only_what_an|Does our EIC comparison use only what an EIC entrant had?]] — *settled · strong*
- `f424` finding (moderate) [[f424_every_number_is_a_validation_median_with|Every number is a validation median with a paired bootstrap over 43 tracks…]]
- `f431` finding (moderate) [[f431_on_every_blind_truth_the_model_minus_ave|On every blind truth the model-minus-Average median per-target gwcorr…]]
- `f433` finding (moderate) [[f433_under_the_fair_protocol_chosen_on_valida|Under the fair protocol (chosen on validation), miniCANDI's blind median…]]
- `f436` finding (moderate) [[f436_on_the_blind_boards_the_fair_shrink_entr|On the blind boards the fair + shrink entry held position 16/26 (MOESM2) and…]]
- `f438` finding (moderate) [[f438_validation_does_not_share_the_blind_set_|Validation does not share the blind set's depth gap. Validation targets are…]]
- `f439` finding (strong) [[f439_the_moesm2_blind_truth_for_chip_seq_was_|The MOESM2 blind truth for ChIP-seq was made by MACS2 at exactly 60 M tags…]]
- `f440` finding (moderate) [[f440_on_validation_the_count_to_p_value_conve|On validation the count-to-p-value conversion is not the height bottleneck:…]]
<!-- crux:ledger:end -->
