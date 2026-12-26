# RNA-seq expression may add information on an epigenomic track at genes only when the cell type has no other track

Conjecture 1 · gaze `gaze4_rna` · 2026-12-25 · status: conjecture, not confirmed

Fairness flag: (ii). RNA-seq is not usable as an input or a training target for the challenge entry. This conjecture informs the later CANDI on Epi4D only.

## Significance if true

RNA-seq is the cheapest and most common functional assay, so it is the natural extra input for a later CANDI. This conjecture bounds its value.
For a cell type with 4 or more epigenomic tracks, expression would add nothing at genes. For a cell type with one track, it would close about a quarter of the gap to the noise ceiling at promoters.
The decision on RNA-seq as an input assay then depends on one number: the share of Epi4D cell types that have RNA-seq and 3 or fewer tracks.

## What is new

Histone marks and accessibility predict expression [1, 2], and imputation models that include RNA-seq as one more assay exist [3]. The value of expression for imputing a track, as a function of how many other tracks the cell type has, was not found in the papers read here.
The search was limited to the references below; it was not a full literature review.

## How sure

Moderate. The effect passed its written prediction on chr12 and chr17 with a wrong-cell control, but the 14 single-assay tracks are all DNase-seq from one lab, and the model is a linear ridge on gene-region means.

## Summary

For each track, a ridge over genes predicted the track's gene-region mean from the cross-cell averages of 9 assays and from every other training track of the same cell type. The gain in held-out-gene R2 from adding the cell type's measured expression was the statistic.
For the 14 cell types with no other track, the gain was +0.043 at promoters on chr8 and chr21, and +0.035 on chr12 and chr17. The expression of a wrong cell type added 0.000. For cell types with 4 or more other tracks the gain was 0.000.
The main limit is that "no other track" and "DNase-seq from one lab" are the same 14 tracks.

## Evidence

### Single-assay cell types gain 0.03 to 0.05 in R2; cell types with 4 or more tracks gain 0.000

![gain by number of other tracks](../figs/expression_gain_by_number_of_other_tracks.png)

Median gain in R2 over cell types, with the bootstrap 95% interval of the median. Fit on chr1 genes, test on the other chromosomes.

| other tracks of the cell type | region | discovery (chr8 + chr21) | wrong-cell control | confirmation (chr12 + chr17) | wrong-cell control |
|---|---|---|---|---|---|
| 0 (14 tracks, 14 cell types) | promoter | +0.043 [0.011, 0.076] | -0.000 | +0.035 [0.013, 0.049] | +0.000 |
| 0 | gene body | +0.035 [0.015, 0.089] | +0.001 | +0.033 [0.013, 0.056] | +0.001 |
| 0 | ring 5 to 20 kb | +0.050 [0.018, 0.069] | -0.000 | +0.033 [0.016, 0.058] | +0.000 |
| 1 to 3 (32 tracks, 10 cell types) | promoter | +0.002 [0.001, 0.004] | +0.001 | +0.002 [0.001, 0.003] | +0.000 |
| 4 or more (219 tracks, 17 cell types) | promoter | 0.000 [-0.000, 0.000] | 0.000 | 0.000 [0.000, 0.001] | -0.000 |

The baseline R2 without expression for single-assay cell types was 0.82 (promoter), 0.61 (body) and 0.56 (ring) on discovery. The gain is 27%, 10% and 11% of the gap between that baseline and the noise ceiling (22%, 10% and 10% on confirmation).
Wilcoxon p over the 14 cell types was 0.0001 to 0.0002 on discovery and 0.0001 to 0.0004 on confirmation. The discovery p-values do not pass the Bonferroni threshold of 1.9e-5 for about 2,700 looks; the confirmation p-values pass the threshold of 0.005 for 10 predictions.

**Limitations.** The model is linear on gene-region means, so a nonlinear model may get more or less from expression. All 14 single-assay tracks are DNase-seq from one lab. The unit of test is the gene, and the claim says nothing about regions far from genes.

- **Data**: 265 training and validation tracks in 40 cell types with RNA-seq; blind tracks excluded.
- **Inputs**: `/project/compbio-lab/mfa76/gaze4_rna/cache/gs_*.npy`, `cache/expr.npz`.
- **Method**: `code/b_reverse.py` (discovery: no argument; confirmation: `chr12,chr17`).
- **Outputs**: `numbers.json` keys `reverse.inputs_0`, `reverse.inputs_1_3`, `reverse.inputs_ge4`, and the same under `reverse_conf`.

### Confirmation test

Prediction P6 in `ATTACK.md`, written before chr12 and chr17 were opened: single-assay cell types have a median gain of at least 0.02 at promoters, bodies and the ring, each interval above 0 and above the wrong-cell control; with 4 or more other tracks the absolute median gain is at most 0.002.
Result: passed on all parts.

## Explanations ruled out

| Boring explanation | Test | Result |
|---|---|---|
| Any expression vector carries a generic "active gene" signal | expression of another cell type in place of the cell type's own | gain 0.000 to 0.001 |
| The baseline was too weak | cross-cell averages of 9 assays added to the baseline | gain fell from 0.052 to 0.043 at promoters; kept |
| An expression proxy computed from the tracks does as well | proxy from training tracks | void for these cell types: the proxy contains the target track (recorded as an artifact) |
| Term-only RNA-seq matches | not testable: too few single-assay cell types to split | open |

## Potential follow-ups

1. **Computation**: count the Epi4D cell types with RNA-seq and 3 or fewer tracks. If the count is small, drop RNA-seq as an input assay.
2. **Computation**: repeat with a masked-input test of miniCANDI on cell types reduced to one input track, with and without a gene-level expression input, on Epi4D (not for the challenge entry).
3. **New data**: single-assay cell types whose one assay is a histone mark, to separate "single assay" from "DNase-seq".

## References

1. Karlić et al., 2010, PNAS, "Histone modification levels are predictive for gene expression": expression is predictable from a few marks at promoters.
2. Dong et al., 2012, Genome Biology, "Modeling gene expression using chromatin features in various cellular contexts": the same across ENCODE cell lines.
3. Schreiber et al., 2020, Genome Biology, "Completing the ENCODE3 compendium yields accurate imputations across a variety of assays and human biosamples": an imputation model with RNA-seq among its assays.

## Data

- EIC tracks: `/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34` (Solar), through the third gaze's cache `/project/compbio-lab/mfa76/gaze3/` (read only).
- RNA-seq: ENCODE gene quantifications listed in `downloads.tsv`; the match per cell type in `cell_match.tsv`.
