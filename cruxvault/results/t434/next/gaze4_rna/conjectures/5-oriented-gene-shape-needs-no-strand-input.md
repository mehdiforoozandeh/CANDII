# The strand-oriented shape of the signal around a TSS and along a gene body may be predicted without a strand or gene-annotation input

Conjecture 5 · gaze `gaze4_rna` · 2026-12-25 · status: conjecture, not confirmed. This is a null with a bound.

Fairness flag: (i). Usable now. It concerns the model inputs; no RNA-seq is involved at run time.

## Significance if true

A gene-annotation input (strand, TSS, gene body) is a cheap design idea for miniCANDI. If the model already places the signal on the correct side of the TSS, that input has no room to help, and the effort goes elsewhere.

## What is new

Marks such as H3K4me3 and H3K79me2 extend downstream of the TSS, and H3K36me3 rises toward the 3' end [1]. This conjecture adds that a model with no strand input, and even a linear baseline on same-cell tracks, reproduces this orientation gene by gene.

## How sure

Moderate. The bound replicated on the confirmation chromosomes for both predictors. The test is on means of 2 kb windows and body deciles, so a finer shape error is not excluded.

## Summary

The asymmetry of a track at a gene is its mean in the 2 kb downstream of the TSS minus its mean in the 2 kb upstream, in transform units. The truth had a median asymmetry of +0.105 on discovery and +0.125 on confirmation.
The pilot model reproduced a share of 1.09 and 1.02 of it, and the linear baseline 0.88 and 0.91. The pilot model's gap to the truth was +0.016 [-0.012, 0.034] and +0.014 [-0.017, 0.036].
The 3' minus 5' gradient along gene bodies had no gap either. Promoter classes (bidirectional, CpG island, long gene, dense region, several TSSs) had excess-error ratios between 0.92 and 1.12.

## Evidence

### The asymmetry gap of the pilot model includes 0

Median over 22 cell types (39 validation targets), bootstrap 95% interval.

| statistic | discovery (chr8 + chr21) | confirmation (chr12 + chr17) |
|---|---|---|
| asymmetry of the truth | 0.105 [0.051, 0.180] | 0.125 [0.066, 0.168] |
| share reproduced, pilot model | 1.085 [0.812, 1.256] | 1.018 [0.844, 1.299] |
| share reproduced, linear baseline | 0.881 [0.676, 0.984] | 0.909 [0.768, 0.995] |
| asymmetry gap, pilot model | 0.016 [-0.012, 0.034] | 0.014 [-0.017, 0.036] |
| gene-by-gene correlation of predicted with true asymmetry: pilot; linear; cross-cell average | 0.751; 0.814; 0.718 | 0.796; 0.856; 0.742 |
| body gradient gap, pilot model | -0.010 [-0.035, 0.015] | -0.013 [-0.031, 0.011] |
| excess-error ratio by promoter class, pilot model: bidirectional; CpG island; long; dense; several TSSs | 1.065; 1.074; 1.106; 0.915; 1.058 | 1.016; 1.116; 1.052; 0.985; 1.060 |

For active marks and accessibility alone, the pilot model over-shot the asymmetry slightly on discovery (gap +0.037 [0.008, 0.090], 14 cell types, p = 0.03); this did not pass the correction for the number of looks.

**Limitations.** The cross-cell average already has a gene-by-gene correlation of 0.72 with the true asymmetry, so most of the orientation is common to all cell types. The model's convolutional context and the DNA input may carry the strand; this test does not say which.

- **Data**: 39 validation targets in 22 cell types.
- **Method**: `code/predsum.py`, `code/c_resid.py`.
- **Outputs**: `numbers.json` keys `resid.ps.all.shape_all`, `resid.ps.all.shape_topP`, `resid.ps.all.prom.excess_ratio_*_p`, and the same under `resid_conf`.

### Confirmation test

Prediction P8 in `ATTACK.md`: share reproduced between 0.75 and 1.3 for both predictors; the pilot model's gap interval includes 0 or the absolute gap is below 0.05; each class ratio between 0.85 and 1.25. Result: passed on all parts.

## Explanations ruled out

| Boring explanation | Test | Result |
|---|---|---|
| The result holds only for weakly expressed genes | the same test on the 20% of genes with the highest expression proxy | share 1.06 (discovery), 1.00 (confirmation); gap includes 0 |
| Only narrow marks are oriented | broad marks tested separately | share 0.91 (discovery); gap includes 0 |

## Potential follow-ups

1. **Computation**: repeat at 25 bp resolution on the first 1 kb downstream of the TSS for H3K4me3, where a nucleosome-scale shape error could hide.
2. **Computation**: none further is planned; the direction "add a strand input" is recorded as low value.

## References

1. Barski et al., 2007, Cell, "High-resolution profiling of histone methylations in the human genome": the positions of histone methylation marks relative to the TSS and the gene body.

## Data

- Pilot-model predictions: `/project/compbio-lab/mfa76/gaze4_rna/pred/`. Gene tables: `cache/genes_<chrom>.tsv`.
