# Cross-cell attention against the ridge blend: result

Date: 2026-12-18. Scope: pilot chromosomes (chr1, chr8, chr21), 43 validation experiments, one fit of each attention variant. Compute used: 20.4 CPU-h of the 400 allowed.

## Answer

The cross-cell attention did not beat the ridge blend. It lost at every model share, that is, at every weight of the miniCANDI prediction in the blend.

- Best ridge blend (model share 0.25): board mean 0.256. Best attention blend (model share 0.25 or 0.625, depending on the variant): 0.283 to 0.284, projected. The attention is worse by about 0.027. The noise of the board mean is 0.005 and the projection error is at most 0.004.
- The attention blend still improved on the model alone: 0.296 to 0.284, a gain of 0.012. The ridge blend gains 0.024 at share 0.625 and 0.040 at share 0.25.
- The attention alone scored 0.290 to 0.297, the same as the model alone (0.296). The ridge alone scored 0.261.
- The attention tied the ridge on broad active marks. It lost on sharp active marks, on repressive marks, on acetylation marks, and in cell types with many training assays.
- The attention did not remove the harm cases of the ridge. At share 0.25 the ridge harms 8 experiments; the attention still harms 5 of them and harms 4 new ones.

By the rule of the order, the attention was therefore not scored genome-wide.

Terms. The board mean is the mean over the 45 validation experiments of the squashed combined rank among the 10 published entries plus ours; lower is better. "Projected" means: computed from the pilot chromosomes and expressed in genome-wide board units (method below).

## What was built

A module of 17,783 parameters (`tools/t434/xcell_attn.py`). For a target cell type and assay, at each 25 bp bin:

- Values: the target assay in every training cell type that has it (1 to about 50 cell types), not only the 5 nearest.
- Query and keys: the other measured assays of the target cell type and of each reference cell type at the bin, compared with a learned distance per target assay. Two global terms are added: the mean correlation over shared assays, and the number of shared assays.
- Four attention heads, then a small network that also reads the same-cell assays through one linear term.
- No parameter belongs to a cell type, so an unseen cell type can be served from its own measured assays.

Three variants were fitted: measured assays only; measured assays plus the cell ontology score that the ridge also uses; and an eDICE-like variant with a learned embedding per cell type, which cannot serve an unseen cell type.

Fit: training experiments only (305 tracks, 52 cell types, 36 assay kinds including the ChIP-seq control). Each training track was predicted from the others (leave one track out). 36 tracks were held out for early stopping and for the choice of variant. No validation or blind experiment was read. The module does not take the model's prediction as an input, because the model's prediction of a training track is in-sample; the module replaces the ridge and is blended with the model exactly as the ridge is.

On the 36 held-out training tracks, the error in log counts was 0.0887, 0.0885 and 0.0880 for the three variants, against 0.1067 for the plain mean of the reference cell types. The module beat the mean on 30 of 36 tracks. The three variants tie.

## Comparison table

Board mean, lower is better. The values for the model and the ridge are the true genome-wide values, recomputed here from the score files. This recomputation is 0.000 to 0.003 above the frozen scorer's own summary (0.2926, 0.2683, 0.2539, 0.2604); the cause is not determined, and all values in the table share the same computation. The attention values are projected from the pilot chromosomes.

| Arm | Model share 0.625 | Model share 0.25 | Model share 0 (no model) |
|---|---|---|---|
| Ridge (genome-wide, true) | 0.271 | **0.256** | 0.261 |
| Attention, measured assays + ontology | 0.284 | 0.286 | 0.297 |
| Attention, measured assays only | 0.287 | 0.283 | 0.294 |
| Attention, learned cell embedding | 0.284 | 0.284 | 0.290 |
| Model alone (share 1) | 0.296 | | |

Attention minus ridge at the same share (ontology variant; 95% interval from a bootstrap over experiments): +0.013 [-0.012, +0.040] at 0.625; +0.030 [-0.006, +0.069] at 0.25; +0.036 [-0.004, +0.078] at 0. The intervals are wide because a few experiments move by a large amount in each direction. The attention is better than the ridge on about 21 of 43 experiments and worse on about 22, but its losses are larger than its wins.

On the raw pilot measures at share 0.25, attention against ridge: error over all bins +6%; error at promoters +12%; error at enhancers +14%; error on the top 1% of predicted bins +14%; error on the top 1% of observed bins +1%; Pearson correlation -0.006; Spearman correlation -0.016. The loss is at regulatory elements and peaks.

### Does the pilot board agree with the genome-wide board?

Yes, to within 0.004. Check: project one ridge share from another with the pilot chromosomes only, and compare with the true genome-wide score (`pilot_agreement.tsv`).

| Projected arm | From | True | Projected | Error | Per-experiment rank correlation of the change |
|---|---|---|---|---|---|
| Ridge 0.25 | Ridge 0.625 | 0.2557 | 0.2539 | -0.0019 | 0.99 |
| Model alone | Ridge 0.625 | 0.2957 | 0.2961 | +0.0004 | 1.00 |
| Ridge alone | Ridge 0.25 | 0.2606 | 0.2569 | -0.0037 | 0.85 |
| Model alone | Ridge 0.25 | 0.2957 | 0.2946 | -0.0011 | 0.99 |

The pilot chromosomes order the ridge shares as the genome does, except that they cannot separate share 0.25 from share 0 (true difference 0.005, projected 0.001).

## By mark group and by availability

Board mean per set, ontology variant (`by_group.tsv`). n is the number of experiments.

| Set | n | Model alone | Ridge 0.25 | Attention 0.25 | Ridge 0.625 | Attention 0.625 |
|---|---|---|---|---|---|---|
| All model experiments | 43 | 0.288 | 0.246 | 0.277 | 0.262 | 0.275 |
| Sharp active | 12 | 0.208 | 0.192 | 0.240 | 0.196 | 0.215 |
| Broad active | 13 | 0.383 | 0.294 | 0.301 | 0.333 | 0.342 |
| Repressive | 6 | 0.336 | 0.310 | 0.344 | 0.306 | 0.332 |
| Other acetylation and H2A.Z | 11 | 0.245 | 0.217 | 0.261 | 0.234 | 0.239 |
| Accessibility | 1 | 0.183 | 0.192 | 0.192 | 0.183 | 0.183 |
| Assay in 3 or fewer training cell types | 4 | 0.404 | 0.208 | 0.250 | 0.208 | 0.219 |
| Cell type with more than 12 training assays | 21 | 0.313 | 0.230 | 0.277 | 0.247 | 0.270 |
| Cell type with 12 or fewer training assays | 22 | 0.264 | 0.261 | 0.278 | 0.276 | 0.281 |

Readings. (1) On broad active marks the attention equals the ridge (0.301 against 0.294; inside the noise for 13 experiments). (2) On rare assays the attention keeps most of the ridge's gain (0.404 to 0.250, against 0.208). (3) The attention loses most in cell types with many training assays (0.277 against 0.230) and on sharp marks, where it is worse than the model alone.

## Helped and harmed, against the model alone

An experiment is helped or harmed when its board score changes by more than 0.02 (`per_experiment.tsv`).

| Arm | Helped | Harmed | Mean change |
|---|---|---|---|
| Ridge 0.625 | 11 | 4 | -0.026 |
| Ridge 0.25 | 17 | 8 | -0.042 |
| Attention 0.625 | 10 | 7 | -0.012 |
| Attention 0.25 | 10 | 9 | -0.011 |

At share 0.25:

- Harmed by the ridge and also by the attention (5): H3K4me1 in CD4-positive alpha-beta memory T cell, H3K9ac in KMS-11, H3K36me3 in upper lobe of left lung, H3K4me3 in testis, H2BK15ac in neural stem progenitor cell.
- Harmed by the ridge, not by the attention (3): H3K27ac in DND-41, H3K9ac in mesenchymal stem cell, H3K9me3 in prostate.
- Harmed only by the attention (4): H3K27ac in amnion, H3K4ac in H1, H4K8ac in IMR-90, H3K27me3 in chorion.
- Helped by the ridge, and the attention lost the gain: H3K4me2 in H9, H3K4me1 in neural stem progenitor cell, H3K9me3 in myoepithelial cell of mammary gland, H3K4me2 in trophoblast cell, H4K20me1 in OCI-LY7, and part of H3K4me3 in adrenal gland.
- Helped more by the attention than by the ridge: H3K79me1 in mesenchymal stem cell (0.500 to 0.083; ridge 0.417), H3K79me2 in NCI-H929 (0.100; ridge 0.167), H2A.Z in IMR-90 (0.233; ridge 0.333), H3K9ac in IMR-90, H4K91ac in trophoblast cell.
- Helped equally by both: H4K20me1 in H1 and in DND-41, H3K27me3 in GM06990.

## What would ship at inference

- The reference panel: the 305 training tracks at 25 bp (52 cell types). On Fir they take 10.8 GB as stored counts. The ridge reads the same store, so the attention adds no new data to ship; it reads all of it for each target where the ridge reads the target cell type, 5 neighbors and the mean.
- The module: 17,783 parameters, below 0.1 MB.
- Unseen cell types: the two variants without a cell embedding can serve them by design, from the new cell type's own measured assays. This was tested on synthetic data only (`tests/test_t434_xcell_attn.py`), not on a real unseen cell type. The embedding variant cannot serve them.

## Why the ridge wins (inference, not measured)

Update, 2026-12-18: this inference was tested in `RIDGE_SPLIT.md`. The neighbor cell types indeed add almost nothing (0.002, noise 0.005). The same-cell regression alone is not enough: the gain appears when the same-cell assays and the cross-cell mean are fitted together per target. Step 2 below is done.

The attention sees more cell types than the ridge, and it ties the ridge exactly where neighbor cell types carry the signal (broad active marks, rare assays). It loses at promoters, enhancers and peaks, on sharp marks, and in cell types with many assays. Those are the places where the other assays of the same cell type are the best predictors. The ridge fits a regression on those same-cell assays separately for each target. The attention module has only one shared linear term for them. So the edge of the ridge is most likely its per-target regression on same-cell assays, and not its choice of neighbor cell types.

## Next steps, ranked

1. **Keep the ridge blend at share 0.25. Do not ship the attention.** Cost: none.
2. **Split the ridge's gain by predictor group** (same-cell assays only; plus the cross-cell mean; plus the nearest cell types), on the pilot chromosomes with the pilot board built here. The ridge code already fits these three nested versions. This tests the inference above directly. Cost: about 15 CPU-h, 2 hours, no training. The pilot board now scores one arm for 43 experiments in about 0.5 CPU-h.
3. **If step 2 shows that the same-cell regression carries the gain: fix the model's use of same-cell assays, not its cross-cell input.** That points at the masking and sampling levers already listed in the room-for-improvement report (a rich cell type is almost never trained in the "one assay hidden" situation). Cost: one seed on pilot chromosomes, about 110 CPU-h.
4. **In-model cross-cell attention (Arm B of the order): not run.** Cost: about 110 CPU-h and 6 or more hours for one seed on the pilot chromosomes, plus the code for a new input pathway that must read reference tracks per window. This result lowers its expected gain: after the fact, cross-cell values beyond the mean were worth 0.012 on the board, against 0.040 for the ridge. My recommendation is to run step 2 first and to start Arm B only if the nearest-cell predictors carry a large part of the ridge's gain.
5. **Optional, cheap: give the attention's output to the ridge as one more predictor**, in place of the 5 nearest cell types. It joins the two strengths and may fix part of the 3 harm cases that the attention removed. Cost: about 20 CPU-h. Expected gain: small (at most the broad-mark and rare-assay experiments where the attention beat the ridge).

## What I could not determine

- The true genome-wide board score of the attention. It is projected from the pilot chromosomes with a measured error of at most 0.004; the deficit is 0.027.
- Why the board mean recomputed from the score files is 0.000 to 0.003 above the frozen scorer's summary.
- The seed noise of the attention module. Each variant was fitted once. The three variants are separate fits and agree within 0.004 at shares 0.625 and 0.25.
- Whether a larger or differently built attention would close the gap. One design was tried, with the best held-out error at step 1,500 of 6,000.
- The cause of the ridge's edge. The section above is an inference from where the attention loses.
- Behavior on a real unseen cell type.

## Files

| File | Content |
|---|---|
| `board.tsv` | every arm: board mean (true or projected), rank among the arms, pilot medians of the eight measures |
| `paired.tsv` | attention against ridge at the same share, every variant, with intervals |
| `pilot_agreement.tsv` | the pilot projection against the true genome-wide board |
| `by_group.tsv`, `per_experiment.tsv` | breakdowns |
| `pilot_scores.tsv` | the frozen scorer's measures of all 13 arms on the pilot chromosomes |
| `train/` | training history and held-out training tracks of each variant |
| `analyze.py` | makes the tables; `gw_w0.tsv` is its input for the ridge alone |
| `DECISIONS.md`, `JOBS.tsv` | decisions and the job ledger |

Fir: `/scratch/mforooz/t434/xcell_attn` (models, predictions for the pilot chromosomes, scores, logs).

**TL;DR:** The eDICE-like cross-cell attention, used in place of the ridge, scored about 0.283 on the validation board against 0.256 for the ridge blend and 0.296 for the model alone (noise 0.005). It ties the ridge on broad active marks and loses at promoters, enhancers and sharp marks, and it does not remove the ridge's harm cases. Keep the ridge blend at share 0.25. The next cheap test (15 CPU-h) is to split the ridge's gain by predictor group, because this result suggests that the ridge's edge is its per-target regression on same-cell assays, not its neighbor cell types.
