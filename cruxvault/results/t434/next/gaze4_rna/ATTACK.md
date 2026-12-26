# Attack on the leads of the fourth data gaze, written before the confirmation chromosomes are opened

Date: 2026-12-25 (Solar clock 2026-12-26 UTC). Status at writing: every number below is from the discovery chromosomes (fits on chr1, tests on chr8 and chr21).
No statistic has been computed on chr12 or chr17. The cache and the pilot-model predictions for chr12 and chr17 are being built.
The confirmation runs in two batches with no change of code or threshold between them: (1) the analyses that need no pilot-model prediction, now;
(2) the analyses on pilot-model predictions, when the CPU prediction jobs end. Both batches use the predictions written in this file.

## Burden of looks

The discovery step made about 2,700 tests in 13 looks (`leads.tsv` has the count per look). The Bonferroni threshold for a discovery p-value is 0.05 / 2,700 = 1.9e-5.
The confirmation step has 10 predictions. A confirmation p-value is judged at 0.05 / 10 = 0.005. The independent unit is the cell type (or the assay, where stated).

## Artifacts caught during discovery (recorded as failures of the first version of a look)

1. **Circular proxy.** The expression proxy "from the cell's training-role tracks" contains the target track when the target is a training-role track.
   This made the proxy look better than expression in the reverse lens (gain of 0.12 R2 for single-assay cells) and gave a correlation of -0.5 between the
   linear baseline's residual and the proxy. Both numbers are void. The proxy is used only for validation targets from here on.
2. **Weak baseline in the reverse lens.** The first baseline had only the cross-cell average of the target assay. The cross-cell averages of the other assays
   are always available to a model. The baseline now has the cross-cell averages of 9 panel assays. The gain from expression in single-assay cells fell from 0.052 to 0.043 at promoters.
3. **The linear baseline knows the target's gain.** The third gaze fitted the linear baseline on the target track itself (chr1). Its agreement with the truth's gain (r = 0.95) is by construction.
   It is not a fair comparator for the gain lead. The fair comparators are the mean gain of the cell's other tracks, and the mean gain of the same lab and assay.
4. **Wilcoxon p-values of ratios** in `numbers.json` test against 0, not against 1. Ratios are judged by their interval only.
5. **Track similarity and gain.** A per-track gain makes centered tracks correlate by the sign of (gain - 1). This could have explained why the lab predicts track similarity.
   It does not: after a per-track fit on the mean track, the agreement with expression between labs is still about 0 (median -0.005 over 8 assays).

## Lead A (attacked): a per-experiment enrichment level at promoters is a nuisance that the pilot model predicts badly and the cell's other tracks predict

Observation. "Gain" is the slope, over protein-coding promoters, of a track's signal on the cross-cell average. Over 262 tracks the gain spans 0.45 to 1.50 (5% to 95%).
The gain and a CpG-island term explain a median 20% (interquartile range 9% to 39%) of the variance of "track minus cross-cell average" at promoters.
Assay and lab do not predict the log gain (leave-one-out R2 0.04 or below); the cell type predicts it (0.31).
For the 45 validation targets, the pilot model's predicted gain correlates 0.59 with the true gain (mean absolute error 0.26 log units; 0.33 for "gain = 1").
The mean gain of the cell's training tracks does as well (0.61; 0.24), and predicts the pilot model's gain error (r = 0.49). An oracle affine rescale of the pilot
model's promoter means removes a median 47% [41%, 59%] of its squared error there (26 cell types): 33% from the offset and 12% from the slope.
Removing the gain and CpG-island term from a track raises the share of tracks whose own cell type's expression is the best match among 40 from 37% to 50% (chance 2.5%).

Boring explanations and their tests on discovery data:

| explanation | test | result |
|---|---|---|
| depth | Spearman of the log gain (assay and lab removed) with log depth | -0.20 (n = 262); small against a spread of 0.37 log units |
| lab or assay | leave-one-out R2 by lab, by assay, by both | 0.04, -0.26, -0.23: no |
| noise in the regressor | the cross-cell average is a mean over many tracks | not tested with data; low risk |
| selection or circularity | the cell-mates are training tracks, the targets are validation tracks, the cross-cell average excludes the cell | independent by construction |
| the linear baseline does it already | see artifact 3 | not a fair comparator |
| the pilot model is small and trained on chr1 only | none possible here | open; this is the main limit |
| promoter definition | the TSS is chosen by the training-average H3K4me3, the same for every cell | cell-independent |
| identity gain is carried by a few cell types | per cell type: 12 up, 2 down, 26 equal; p = 0.048 | weak by cell type; the track-level gain is concentrated in the Ren-lab cell types |

Predictions for chr12 + chr17:
- **P1.** The oracle affine rescale removes at least 30% (median over cell types) of the pilot model's squared error of promoter means; the lower end of the interval is above 20%.
- **P2.** Pearson of predicted with true log gain: pilot model below 0.75; cell-mates at least 0.45; same lab and assay below 0.3. The mean of pilot and cell-mates has a lower mean absolute error than the pilot model. The correlation of the pilot model's gain error with (cell-mates minus pilot) is at least 0.3.
- **P3.** Over all tracks: leave-one-out R2 of the log gain by cell type at least 0.2; by lab at most 0.1; by assay and lab at most 0.1.
- **P4.** Share of tracks with own cell type's expression ranked first: at least 8 points higher after the gain and CpG-island term are removed; more cell types up than down.

## Lead B (attacked): between labs, the similarity of two cell types' tracks does not follow the similarity of their expression

Observation. For 8 assays measured by 2 or more labs, the Spearman correlation of track similarity (1 kb, centered) with expression similarity is 0.34 [0.16, 0.39] over
pairs of cell types from the same lab and 0.02 [-0.18, 0.10] over pairs from different labs. Same-lab pairs are more similar; the same-lab flag alone explains a median 16% of the
variance of track similarity (52% for H3K9me3). Lab-matched centering and a per-track gain fit do not repair the between-lab pairs.

| explanation | test | result |
|---|---|---|
| per-track gain | similarity after a per-track fit on the mean track | between-lab agreement still -0.005; the same-lab flag explains more (25%) |
| lab mean offset | lab-matched centering | between-lab agreement 0.03 median; no repair |
| restricted range of expression similarity between labs | SD of expression similarity, same-lab against different-lab pairs | 0.33 to 0.40 against 0.24 to 0.26: a partial range restriction, which lowers but does not zero a correlation |
| RNA-seq lab and subtype | expression similarity is higher within one RNA-seq lab (+0.27) and subtype (+0.21) | open: it adds noise to expression similarity for between-lab pairs; partial coefficients are mixed |
| lab and cell-type family are confounded | none possible in this dataset | open; named in the conjecture |
| known | the third gaze found a lab-specific GC response | this adds a biological yardstick (expression); it is a smaller, different claim |

Prediction for chr12 + chr17:
- **P5.** Over the multi-lab assays: median same-lab Spearman at least 0.2; median different-lab Spearman at most 0.1; same-lab above different-lab in at least 6 of 8 assays.

## Lead C (attacked): expression adds information on a track at genes only when the cell type has no other track

Observation. Gain in held-out-gene R2 from adding the cell's measured expression to a gene-level ridge: single-assay cell types (14 tracks, 14 cell types, all DNase-seq)
+0.043 at promoters (27% of the gap to the noise ceiling), +0.035 in gene bodies, +0.050 in the 5 to 20 kb ring; the expression of a wrong cell type adds 0.000.
With 1 to 3 other tracks: +0.002. With 4 or more: 0.000 [-0.0001, 0.0003].

| explanation | test | result |
|---|---|---|
| generic expression level | expression of another cell type in place of the cell's own | +0.000 to +0.001 |
| weak baseline | cross-cell averages of 9 assays added to the baseline | gain fell from 0.052 to 0.043; kept |
| term-only biosample match | split by match quality | the single-assay cell types hold both kinds; too few to split (reported in the conjecture) |
| one assay, one lab | all 14 single-assay tracks are DNase-seq from one lab | the claim is limited to DNase-seq |

Prediction: **P6.** Single-assay cell types: median gain at least 0.02 at promoters, bodies and the ring, each with an interval above 0, and above the wrong-cell control. Four or more other tracks: absolute median gain at most 0.002.

## Lead D (attacked): the pilot model's error is only weakly tied to expression, and an expression-stratified evaluation ranks the two models the same

Observation. At equal predicted level, the excess error (error minus noise floor) of the pilot model in the 20% most cell-specific genes is 1.09 [1.05, 1.20] times that of the other genes at promoters
and 1.07 [1.01, 1.29] in gene bodies. The top 20% hold 26% of the excess error. The signed residual correlates -0.14 (level removed) with cell-specific expression.
The pilot model is worse than the linear baseline by a median 55% at promoters and 28% in bodies; restricted to cell-specific genes, by 67% and 27%. The winner changes for 3 of 39 targets at promoters and 1 of 39 in bodies.
The relative difference over all genes and over cell-specific genes has a Spearman correlation of 0.94 (promoters) and 0.87 (bodies) across targets.

Limits: one pilot model; the linear baseline was fitted on the target; 22 cell types. No discovery p-value here passes the corrected threshold. This is a null with a bound, not an effect.

Prediction: **P7.** Winner changes for at most 4 of the targets at promoters and at most 4 in bodies; Spearman at least 0.8 for both; the excess-error ratio of the pilot model at promoters is between 1.0 and 1.25.

## Lead E (attacked): the oriented shape of the signal around the TSS and along the gene body is reproduced without a strand input

Observation. The truth is asymmetric around the TSS (downstream 2 kb minus upstream 2 kb: +0.105 transform units over all targets, +0.36 for H3K4me3 over all its tracks). The pilot model reproduces a median 1.09 of it
and the linear baseline 0.88; the gap of the pilot model is +0.016 [-0.012, 0.034]. Gene by gene, the predicted asymmetry correlates with the true one: pilot 0.75, linear 0.81, cross-cell average 0.72.
The 3' minus 5' gradient along bodies has no gap either (-0.010 [-0.035, 0.015]). Promoter classes at equal level: bidirectional 1.07, CpG island 1.07, long genes 1.11, dense regions 0.92, several TSSs 1.06.

Prediction: **P8.** Median share of the asymmetry reproduced is between 0.75 and 1.3 for both predictors; the interval of the pilot model's asymmetry gap includes 0 or the absolute gap is below 0.05; each promoter-class ratio of the pilot model is between 0.85 and 1.25.

## Lead F (attacked, failed the correction): expression improves the choice of neighbor cell types when few assays are known

Observation. Adding expression similarity to the similarity from one known assay raises the rank correlation with the true track similarity by 0.031 [0.000, 0.090] (26 cell types, p = 0.029),
and by 0.117 [0.029, 0.154] on validation targets (22 cell types, p = 0.002). With all known assays the gain is 0.000. Neither p-value passes 1.9e-5. The single known assay was the first in alphabetical order.
The truth (track similarity) is itself dominated by the lab (lead B), which a lab-blind predictor cannot match. Status: dead as a discovery lead. **P9** is recorded for completeness: the validation-target gain is above 0 with p < 0.05.

## Lead G (known, not attacked further): the cell-specific part of expression is only partly readable from the tracks

Observation. A ridge on 9 assays by 9 gene regions, with the cell type held out, gives R2 = 0.54 for expression; the mean expression of the other cell types gives 0.71.
With that mean as a feature, the tracks improve on it by a skill of 0.16 [0.08, 0.21]; the correlation with the cell-specific part is 0.45. The cross-cell averages alone give -0.03.
This agrees with the literature on predicting expression from histone marks. **P10** (a sanity check of the pipeline): skill between 0.05 and 0.25, correlation with the cell-specific part between 0.3 and 0.55.

## Not attacked

- Per-assay and per-region table of the cell-specific correlation with expression (census material).
- Flagged tracks whose own expression ranks below 5 (a list for a later identity check; lab and gain confound it).
