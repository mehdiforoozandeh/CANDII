---
id: q90
type: question
schema: 3
title: Can a count-space model like miniCANDI be scored fairly on the EIC board of signal p-value entrants, through an exact count-to-p-value pipeline or a change of the model's output?
parent: q6
created: "2026-11-22T13:58:48"
updated: "2026-11-22T13:58:48"
---

# q90 — Can a count-space model like miniCANDI be scored fairly on the EIC board of signal p-value entrants, through an exact count-to-p-value pipeline or a change of the model's output?

Parent:: [[q6_how_closely_does_a_map_h_reproduce_the_l]]

## ELI5

_(one sentence a science undergraduate follows — the correct terms, any beyond that glossed in 10 words or fewer)_

## TL;DR

_(one paragraph: what this asks, and what would settle it)_

## Question

Can a count-space model like miniCANDI be scored fairly on the EIC board of signal p-value entrants, through an exact count-to-p-value pipeline or a change of the model's output?

## Bears on

an exact, tested conversion shows how much of the chain's p-value error is the map and how much is the predicted counts

## Protocol

<!-- optional (engine 1.4 / spec 11): the pre-registered rules — endpoints, arms, thresholds,
     scope — fixed BEFORE any run. `crux deck` surfaces this as the pre-registration note. -->
_(optional: the pre-registered rules — endpoints, thresholds, scope — locked before any run)_

<!-- crux:ledger:start -->
**11 children** · open 1, leaning 7, settled 3, parked 0 · 18 finding(s) on this question

- `h90` [[h90_max_s_quantile_normalization_rule_and_hi|Max's quantile-normalization rule and his 1 bp MACS2 formula together reproduce the organizers' signal p-value pipeline exactly, so a count route can be converted without a conversion error of its own]] — *settled · strong*
- `h91` [[h91_peaks_kept_by_the_encode_naive_overlap_r|Peaks kept by the ENCODE naive-overlap rule across two halves of the reads (an entrant-side analogue of the pseudoreplicate-overlap set) bring the count route's normalized score close to the score it gets with the truth's own peaks]] — *leaning · moderate*
- `h92` [[h92_the_blind_board_gap_comes_from_convertin|The blind board gap comes from converting predictions at the paired-end blind rows' full read depth, while the 2019 truth was made at about 30 M read pairs, so the 20 M read cap undershoots on paired-end rows]] — *settled · strong*
- `h93` [[h93_on_the_blind_cells_minicandi_s_predicted|On the blind cells, miniCANDI's predicted values are weak because the blind rows lie outside the training range of the depth and run-type covariates (deep paired-end versus mostly single-end near 30 M reads)]] — *leaning · moderate*
- `h94` [[h94_a_per_assay_affine_ensemble_of_minicandi|A per-assay affine ensemble of miniCANDI with the training Average adds little, because miniCANDI already reads the Average as an input]] — *open*
- `h95` [[h95_a_per_assay_monotone_map_fitted_without_|A per-assay monotone map fitted without blind truth (on training or validation tracks, or onto the Average's value distribution) recovers most of miniCANDI's blind Pearson and MSE loss, because the loss is a crushed background and low peaks with correct bin order]] — *leaning · moderate*
- `q91` _(Q)_ [[q91_why_does_our_chip_reprocessing_of_the_bl|Why does our ChIP reprocessing of the blind set differ from Jacob Schreiber's SE tracks before the p-value step, when the DNase track is byte-identical?]] — *leaning · moderate*
- `q94` _(Q)_ [[q94_which_part_of_minicandi_s_training_or_ar|Which part of miniCANDI's training or architecture keeps its blind predictions below the observed value scale (background at 0.58 of the observed total, peaks 3-10 times low), when the Average it takes as input already carries values that place 1st on the original-truth board?]] — *leaning · moderate*
- `q96` _(Q)_ [[q96_why_do_our_observed_blind_reads_scored_a|Why do our observed blind reads, scored as an entry, place only 17 of 26 on the original-truth board while validation reads place 1 of 11?]] — *leaning · moderate*
- `q97` _(Q)_ [[q97_why_does_minicandi_s_predicted_p_value_t|Why does miniCANDI's predicted p-value track correlate only 0.36 with the EIC blind truth when our observed reads, converted the same way, reach 0.72?]] — *settled · strong*
- `q103` _(Q)_ [[q103_can_synthetic_training_data_generated_fr|Can synthetic training data, generated from biology and covariate priors measured on the EIC training data, make miniCANDI rank first on the EIC blind board?]] — *leaning · weak*
- `f391` finding (moderate) [[f391_3_experiments_only_one_per_assay_class_t|3 experiments only, one per assay class; the model-side test needs blind…]]
- `f393` finding (moderate) [[f393_3_experiments_reproduction_exact_placeme|3 experiments; reproduction exact, placements are observed-read rungs, not…]]
- `f395` finding (moderate) [[f395_3_experiments_observed_reads_how_to_make|3 experiments, observed reads; how to make two halves from a model's…]]
- `f396` finding (moderate) [[f396_3_experiments_observed_reads_nmse_vs_the|3 experiments, observed reads, nMSE vs the exact formula; no model retrained]]
- `f397` finding (moderate) [[f397_a_one_command_pipeline_score_entry_py_ru|A one-command pipeline (score_entry.py + run_entry.sh) takes predict.py's NB…]]
- `f398` finding (moderate) [[f398_the_count_to_signal_code_assumed_rl_24_2|The count-to-signal code assumed (rl+24)/25 bins per read; the store rule…]]
- `f399` finding (moderate) [[f399_the_entry_pipeline_also_runs_on_the_eic_|The entry pipeline also runs on the EIC validation board (42 of 45…]]
- `f400` finding (moderate) [[f400_first_minicandi_scores_on_the_eic_valida|First miniCANDI scores on the EIC validation board (final model, seed 0, not…]]
- `f401` finding (moderate) [[f401_all_8_minicandi_validation_predictions_f|All 8 miniCANDI validation predictions (final model, seed 0, not…]]
- `f403` finding (moderate) [[f403_wide_grid_recalibration_n_divided_by_a_p|Wide-grid recalibration (n divided by a per-assay factor) made the…]]
- `f404` finding (weak) [[f404_interim_30_of_42_predicted_validation_ex|INTERIM, 30 of 42 predicted validation experiments: miniCANDI seed 0 raw…]]
- `f405` finding (moderate) [[f405_the_validation_error_of_minicandi_s_mean|The validation error of miniCANDI's mean predictions is a scale error, not a…]]
- `f406` finding (moderate) [[f406_on_the_same_30_validation_experiments_a_|On the same 30 validation experiments, a 20 M read-depth cap on ChIP tracks…]]
- `f407` finding (moderate) [[f407_averaging_the_final_model_s_predicted_me|Averaging the final model's predicted mean with the base model's (neither…]]
- `f409` finding (moderate) [[f409_40_of_46_targets_chr9_chr21_one_model_se|40 of 46 targets, chr9 + chr21, one model seed; the model part is not yet…]]
- `f413` finding (moderate) [[f413_deep_diagnosis_6_investigations_no_silen|Deep diagnosis (6 investigations): no silent error in the scorer, the…]]
- `f415` finding (moderate) [[f415_self_consistent_conversion_each_blind_ro|Self-consistent conversion (each blind row's depth set to the predicted…]]
- `f423` finding (moderate) [[f423_with_blind_reads_capped_at_50_m_as_in_20|With blind reads capped at 50 M as in 2019, miniCANDI (extension-count…]]
<!-- crux:ledger:end -->
