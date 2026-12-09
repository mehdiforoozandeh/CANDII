# t406 ideas: model and training fixes for the EIC blind gap

Read-only study, 2026-12-08; no job submitted. Blind numbers are descriptive and select nothing. "Average" is the per-position mean of the training tracks of the target assay. Paths are relative to `results/t406/`.

## Facts that set the ranking (recomputed per track from `baselines/entrants_long_*.tsv`, checked against `entrants_gwcorr.tsv`)

- On blind, miniCANDI is above the Average on 22 of 51 tracks (paired median -0.018). On validation it is above on 33 of 43 (+0.070). Avocado has the same pattern (0.598 to 0.382).
- The paired deficit to the best entrant (Li and Guan) is -0.019 on 33 broad tracks, -0.063 on 12 narrow tracks (0 wins) and -0.143 on 6 accessibility tracks (0 wins).
- On the 3 blind DNase-seq targets the log-space r is 0.63 to 0.68, gwcorr is 0.41 to 0.50, and the Average has 0.55 to 0.83 (`decomposition/decomposition_blind.tsv`). Clipping at the 99.9th percentile raises blind gwcorr from 0.357 to 0.424 (`anatomy/anatomy_blind.tsv`, `pred_r_winsor999`). The tallest bins carry the loss.

## Ranked fixes

Unless stated, a fix should move gwcorr, mse and mse1obs, and its validation is the sparse validation set plus the board of fix 1.

1. **Paired-end hold-out board (enabler).** Hold out the 13 paired-end histone training experiments (12 Bernstein, 76 bp, cells C25 and C31; ENCSR987PNT), retrain, and score them and the 2 paired-end validation tracks against the official EIC bigWigs. Evidence: counted on Fir `tables/eic_v1_3/measurements.tsv`; the holdout of PR 86 keeps narrow 100 bp or Snyder rows only (`tools/t412/fastloop/prep.py`). Targets: run-type shift, few inputs. Cost: 16 GPU-h (`recipe_arms.py` SCALE_TIME), 300 CPU-h, 2 days. Risk: n = 15, 6 broad; the lab is in training. Second fold: leave-Costello-out (28 training, 5 validation experiments).
2. **Trained Average blend in p-value space.** Per assay, a x model + b x Average + c, fitted on training tracks with out-of-fold model predictions (from fix 1). Evidence: this map lifts CANDI from 0.252 to 0.467 on blind, level with rank 1 (`baselines/tcfloor.tsv`; Max, `key_findings.md` line 18). Ocelot blends a quantile-normalized average with cross-validated weights (PMC9075108). The t406 blend test failed (-0.0045), but it used a count-space Average and equal weights. Targets: low peaks, DNase-seq, lab shift. Cost: 300 CPU-h, 2 days. Risk: in-sample predictions inflate a; the PI rejected a post-hoc peak shrink (q93). Validation: fit on fold 1, test on fold 2.
3. **Unclipped input height.** The `pearson` input transform clamps at +-30 SD (`tools/minicandi/components.py` L66, L450-452) in the final recipe. 36 of 51 blind targets read DNase-seq alone or DNase-seq with H3K4me3 (`sparse/blind_profile.tsv`). Step 1 (20 CPU-h): measure the share of clipped input bins and the error at those bins on validation. Step 2: add a log1p channel, 1 retrain. Targets: low peaks. Risk: the clipped share is not measured; the transform was chosen on count metrics (f97).
4. **Auxiliary p-value head on the official EIC training tracks.** A second head on the decoder features predicts arcsinh(-log10 p) as a residual to the leave-one-cell-out p-value Average, with squared error. Evidence: `tools/minicandi` has no p-value output (two greps; `has_signal` is a table column only, `dataset.py` L262). The Average is an input feature only (`rungs/unet.py` L366). Every entrant trained on transformed p-values (Schreiber 2023, Table 1). The count route cannot pass the blind floor, 0.724 (broad 0.604). Targets: low peaks, DNase-seq, conversion loss (0.07). Cost: 300 CPU-h to bin 312 bigWigs, 3 days of code, 48 GPU-h for 3 seeds. Risk: the headline leaves the count route (q90), which is a PI decision. Validation: head against count route, same seeds.
5. **Final model on train + validation, 3-seed mean.** `train_on_validation` exists (`dataset.py` L91); the blind entry did not use it (`EIC_PROTOCOL_AUDIT.md`). Only 3 validation tracks are in blind cells (C12, C31), so the gain is from 45 more targets. Max measured 0.30 to 0.333 r_spec for a 5-run mean of CANDI. Cost: 48 GPU-h. Validation: fix 1 only.
6. **Gradient-boosted tree member in p-value space.** Ocelot features: neighborhood statistics of the inputs and their difference from the Average. `tools/t406/xcell_regress.py` has a `tree` backend in count space. The member joins the blend of fix 2. Cost: about 2,000 CPU-h, 4 days. Risk: overlap with PR 85.
7. **Longer context for broad marks** (`context_bins` 1024 = 25.6 kb; `n_levels` allows 5). The broad deficit to rank 1 is -0.019; in the lowest third of floors every entry has about 0.22.

## Refuted or already done

- Test-time adaptation: 0 of 148 blind inputs are out of range (`covshift/COVSHIFT.md` item 8). The shift is on the target side, and 22 targets have one input.
- Rank-normalized inputs: tested; imputation fell 0.09 to 0.11 (f97).
- Group DRO over labs: the Snyder lab has one histone training experiment.
- Sharpness covariates: a full target-setup swap moved gwcorr -0.009 (`covcf/COVCF.md`).
- Per-assay heads: the head has a per-track bias and embedding (`components.py` L514).
- Matching the truth autocorrelation (opinion): a predicted mean is smoother than one noisy track; no test shows that the fine structure is predictable.

## Not checked

Fir `notes_mirror` is absent; Max's GitHub notes were read, his newest sprint reports and Nibi were not. The clipped share of input bins. Whether CANDI's blend used out-of-fold predictions. Results of PR 85 and PR 86. Costs are estimates. Ocelot was read through a summarizer. All model numbers are one seed.
