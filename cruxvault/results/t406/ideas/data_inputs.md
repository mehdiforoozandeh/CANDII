# Fixes for the EIC blind gap: data, processing and inputs (2026-12-08)

Read-only; no job submitted. Sources: Fir `tables/eic_v1_3`, Nibi `/scratch/mforooz/t399/blind/tables`, `baselines/entrants_gwcorr.tsv`, Schreiber 2023, Max's `notes/key_findings.md` (GitHub), Ocelot (PMC9075108).

## Facts checked first

- The paper names the cause (p. 6): single-end (SE) duplicate removal keeps one read start per position and strand, and paired-end (PE) removal keeps more. PE peaks are therefore higher. Max's finding 5 agrees: the tail of the level shift is 32 % depth, and the rest is SE duplicate removal.
- Our training views contain no PE-style view. The `nodedup` view (312 rows) is the nearest: it lifts the SE cap.
- Fragment length is not the shift. Blind extension size has median 192 bp (broad) and 213 bp (narrow); training has 178 and 145. The 402 bp of ENCSR987PNT is an outlier.
- The per-assay table changes the picture of the gap. miniCANDI is below the Average on 6 of 8 blind assays, by 0.01 to 0.07, except DNase-seq: 0.439 against 0.796 on the original truth, and 0.729 (best entry) on the SE-reprocessed truth.
- Existing validation does not order methods as blind does: Spearman -0.4 over the 5 entries scored on both boards (computed from `entrants_gwcorr.tsv`; entrants retrained between rounds).

## (a) PE versions of training experiments

PE reads exist for 42 of 291 non-control experiments: 38 training (21 DNase-seq, 13 histone, 4 ATAC-seq) and 4 validation, plus 2 controls. I counted the rows that carry an `se` view, and I confirmed 3 experiments on the ENCODE portal. The other 249 are SE libraries; no mates exist, so no PE version can be built. 21 of the 42 (18 training DNase-seq, 2 validation DNase-seq, 1 validation H3K9ac) have no PE base in `eic_v1_3` (`missing.tsv`: "not built"). 12 of the 13 PE histone experiments are Bernstein, 76 bp, cells C25 and C31.

## (b) Best fair blind-like proxy

Call it the PE-truth fold. Targets are the 42 PE-read experiments, scored against their PE base (the original-truth analog) and against their `se` view after training-reference quantile normalization (the normalized-truth analog). Retrain with every view of these experiments removed from targets and from the Average, and give each target cell at most 3 SE inputs (`sparse/THINNING_RULE.md`). Accept the proxy only if the current recipe shows the three blind signatures there: top-1 % ratio near 0.13, model at or below the Average, and DNase-seq worse on PE truth than on SE truth. Limits: 15 histone targets in 3 cells, 1 lab dominant, no H3K9me3. The acceptance step reads blind descriptive facts and selects no model.

## Ranked fixes

1. **Build the PE-truth fold.** Every later choice needs a proxy that has the shift. Cost: 1 retrain plus the item 2 builds. Risk: low power.
2. **Build the 21 missing PE bases, and decode DNase-seq in PE mode.** Evidence: the DNase-seq sign flip between the two truths. Moves: DNase-seq gwcorr and MSE measures (3 of 51 tracks, so the median does not move). Cost: restore FASTQs from nearline, 21 pipeline runs. Risk: low. Validate on the fold's 23 DNase-seq targets.
3. **PE-duplicate target view for all 291 experiments.** Mechanism: thin the `nodedup` reads with a keep rule fitted on the 42 experiments that hold PE base, `se` and `nodedup` together, with one PCR-duplication factor per library; train it as a view and decode blind in it. Targets: low peaks. Moves: gwcorr, mse1obs. Cost: a count rebuild and 1 retrain. Risk: high; Max found that views plus covariates fixed only non-peak bins, and learned heads gave at most one quarter. Cheap pre-test: decode validation with `dedup_on` = 0 and compare with the 37 held `nodedup` validation views. The covariate counterfactual changed four columns and never `dedup_on`.
4. **Per-assay cross-fitted affine blend with the training-only Average.** Evidence: the same map moved CANDI from 0.2517 to 0.4666 (`baselines/tcfloor.tsv`); Max's findings 15 and 16. Our plain mean blend was null on validation, where the model already beats the Average. Fit on the fold. Moves: all 9 measures. Cost: CPU only. Risk: it mostly returns the Average for H3K4me3 and ATAC-seq.
5. **Copy-number prior from the cell's own inputs.** Mechanism: scale the prediction by a 100 kb ratio of the cell's control to the mean control. Evidence: blind cells are cancer lines; one MYCN window holds 0.99 % of a BE2C track (Max finding 6; paper Discussion). Moves: gwcorr on heavy-tailed truth. Cost: small. Risk: untested. Validate on validation cells with amplifications.
6. **Train on training plus validation, and add validation tracks to the Average.** Evidence: `EIC_PROTOCOL_AUDIT.md`. Cost: 1 retrain.
7. **Quantile-normalize the output to a training-only assay reference** for the normalized board. Evidence: Ocelot ablation; Max ("only quantile normalization helps on every scale"). Moves: MSE measures only.
8. **Check the depth bookkeeping.** Max reads the blind truth at 60 M tags (30 M pairs) and training truth at 30 M or less; we use 50 M.
9. **Rank-normalized count inputs: low priority.** 0 of 148 blind inputs are out of range (`covshift`); the target shifts, not the inputs.
10. **PE covariate alone, and weighting by cell characterization: refuted.** The covariate counterfactual gave -0.009. Ocelot found no gain from cell-similarity weights.

## Not checked

- The Fir notes mirror path does not exist (`notes_mirror` absent); I read Max's GitHub notes instead, not his sprint reports.
- I did not verify that the PE FASTQs are intact on nearline.
- I found no file for the claim that ENCSR987PNT is a +4 SD peak outlier.
- No signal was opened; items 3 and 5 have no measured effect size.
- PR 86 was read by its description only.
