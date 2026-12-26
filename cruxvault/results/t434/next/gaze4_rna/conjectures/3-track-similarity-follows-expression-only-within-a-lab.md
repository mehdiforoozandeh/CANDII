# Between labs, the similarity of two cell types' tracks may carry no information on the similarity of their expression

Conjecture 3 · gaze `gaze4_rna` · 2026-12-25 · status: conjecture, not confirmed

Fairness flag: (i). Usable now. RNA-seq is used only as a yardstick for biology; the proposed change (a lab-aware cell-type similarity) needs no RNA-seq at training or run time.

## Significance if true

miniCANDI, its cross-cell average baseline, and any nearest-cell-type method use the similarity of tracks as a stand-in for the similarity of cell types.
If that similarity is biological only inside one lab, a cross-lab neighbor is chosen for its lab and not for its biology. The model should then receive the lab as a covariate, or its cross-cell statistics should be built lab-aware.
The lab of an experiment is recorded metadata, which the PI ruled fair for the challenge entry.

## What is new

The third gaze found a lab-specific response to GC content. Batch effects by lab in ENCODE and Roadmap data are known [1, 2]. This conjecture adds an external biological yardstick, expression, and a size: the agreement of track similarity with expression similarity is 0.34 inside a lab and 0.02 between labs.

## How sure

Moderate. The pattern passed its written prediction in 7 of 8 assays on the confirmation chromosomes. In EIC, lab and cell-type family are confounded, so "lab" may partly be "tissue against cell line".

## Summary

For each of 8 assays measured by two or more labs, the similarity of two cell types' tracks (1 kb, cross-cell average removed) was compared with the similarity of their expression, over pairs of cell types.
Over pairs from the same lab the Spearman correlation had a median of 0.34 on discovery and 0.37 on confirmation. Over pairs from different labs it was 0.02 and 0.01.
The same-lab flag alone explained a median 16% of the variance of track similarity. A lab-matched average and a per-track level fit did not repair the between-lab pairs.

## Evidence

### Same-lab pairs 0.34, different-lab pairs 0.02

![within and between labs](../figs/track_similarity_follows_expression_only_within_a_lab.png)

| statistic (median over 8 multi-lab assays, interval over assays) | discovery (chr8 + chr21) | confirmation (chr12 + chr17) |
|---|---|---|
| Spearman, pairs from the same lab | 0.343 [0.160, 0.388] | 0.371 [0.162, 0.392] |
| Spearman, pairs from different labs | 0.020 [-0.175, 0.095] | 0.008 [-0.101, 0.129] |
| difference | 0.314 [0.230, 0.385] | 0.311 [0.238, 0.395] |
| variance of track similarity explained by the same-lab flag | 0.155 | 0.139 |
| the same, after a per-track level fit | 0.247 | 0.233 |

The unit is the assay (n = 8). The Wilcoxon p of the difference is 0.016 on both sets; with 8 units the smallest possible two-sided p is 0.008, so this test cannot reach the corrected threshold of 0.005. The claim rests on the replication of the pattern, assay by assay (7 of 8 on confirmation; H3K36me3 is the exception on both sets).

**Limitations.** Pairs of cell types are not independent. Between-lab pairs have a narrower range of expression similarity (SD 0.24 to 0.26 against 0.33 to 0.40), which lowers a correlation but does not make it zero. The RNA-seq has its own lab effect (census), which adds noise to expression similarity between labs.

- **Data**: training and validation tracks of 9 assays in 40 cell types with RNA-seq.
- **Inputs**: 1 kb track matrices from the third gaze's cache; `cache/expr.npz`.
- **Method**: `code/d_cells.py` (discovery: no argument; confirmation: `chr12,chr17`).
- **Outputs**: `numbers.json` keys `cells.d3`, `cells.d3_summary`, and the same under `cells_conf`.

### The lab flag alone ranks neighbor cell types better than expression or than the cell type's known tracks

For each track, candidate neighbor cell types were ranked by the true similarity of their track of the same assay. Three predictors of that ranking were scored by Spearman correlation (median over cell types).

| predictor of the neighbor ranking | discovery | confirmation |
|---|---|---|
| same-lab flag | 0.450 [0.208, 0.528] | 0.417 [0.222, 0.500] |
| similarity of all other known tracks | 0.379 [0.317, 0.483] | 0.382 [0.327, 0.512] |
| similarity of expression | 0.265 [0.134, 0.434] | 0.261 [0.162, 0.404] |
| expression, candidates restricted to the same lab | 0.422 [0.220, 0.584] | 0.434 [0.344, 0.543] |
| other known tracks, candidates restricted to the same lab | 0.417 [0.242, 0.618] | 0.427 [0.252, 0.654] |

**Limitations.** This table was not a written prediction. It is descriptive support.

### Confirmation test

Prediction P5 in `ATTACK.md`: median same-lab Spearman at least 0.2; median different-lab Spearman at most 0.1; same-lab above different-lab in at least 6 of 8 assays. Result: passed (0.371; 0.008; 7 of 8).

## Explanations ruled out

| Boring explanation | Test | Result |
|---|---|---|
| A per-track level makes centered tracks correlate | similarity after a per-track fit on the mean track | between-lab agreement -0.005 (discovery), 0.009 (confirmation) |
| A lab mean offset | lab-matched centering | between-lab agreement 0.028 (discovery), 0.020 (confirmation); no repair |
| Restricted range between labs | SD of expression similarity by pair type | partial; see limitations |
| Lab is confounded with cell-type family | none possible in EIC | open |

## Potential follow-ups

1. **Computation**: give miniCANDI the lab as a fifth covariate on the input and output side, and score it on the validation set. The prediction: a gain that concentrates in targets whose cell type has tracks from two or more labs.
2. **Computation**: build the cross-cell average per lab where a lab has 5 or more tracks of the assay, and compare it with the pooled average as a baseline.
3. **New data**: Epi4D has the same cell type measured by several labs. Track similarity of the same cell type between labs, against different cell types inside one lab, would separate lab from cell-type family.

## References

1. Schreiber et al., 2023, Genome Biology, "The ENCODE Imputation Challenge: a critical assessment of methods for cross-cell type imputation of epigenomic profiles": the challenge data, with batch and quality differences between experiments.
2. Ernst and Kellis, 2015, Nature Biotechnology, "Large-scale imputation of epigenomic datasets for systematic annotation of diverse human tissues": imputation by nearest cell types chosen by track similarity.

## Data

- EIC tracks through `/project/compbio-lab/mfa76/gaze3/` (read only); lab per experiment from the third gaze's index.
- RNA-seq: `downloads.tsv`, `cell_match.tsv`.
