# An evaluation restricted to cell-specifically expressed genes may rank models the same as an evaluation over all genes

Conjecture 4 · gaze `gaze4_rna` · 2026-12-25 · status: conjecture, not confirmed. This is a null with a bound.

Fairness flag: (i). Usable now. It is an evaluation choice; RNA-seq would be used only to define gene sets, and the conjecture says that this is not needed.

## Significance if true

A natural worry is that a model scores well on the genome-wide average while it misses the genes that define a cell type. If the two rankings agree, the project does not need an expression-weighted metric,
and the headline metrics stay as they are. The small remaining effect has a direction: the pilot model under-predicts active marks at cell-specifically expressed genes.

## What is new

The challenge used genome-wide metrics and metrics at promoters, genes and enhancers [1]. A metric stratified by the measured cell-specific expression of the same cell type was not found in the papers read here. The result is a bound from two predictors only.

## How sure

Low to moderate. Two predictors (one pilot model and one linear baseline) on 39 targets cannot show that every pair of models will agree. The bound itself replicated.

## Summary

Genes were split by the cell-specific part of expression (top 20% by absolute value against the rest). At equal predicted level, the pilot model's excess error (squared error minus the noise floor) at promoters was 1.09 times higher in the top 20% on discovery and 1.10 times on confirmation.
The top 20% of genes held 26% and 25% of the excess error. The comparison "pilot model against linear baseline" changed its winner in 3 of 39 targets at promoters and in 1 and 0 of 39 in gene bodies. The Spearman correlation between the all-gene and the cell-specific-gene comparison was 0.94 and 0.94 at promoters.

## Evidence

### Excess error ratio 1.09, share of excess error 26%

![pilot error against expression](../figs/pilot_error_against_cell_specific_expression.png)

Median over 22 cell types (39 validation targets in cell types with RNA-seq), bootstrap 95% interval. The ratio is judged against 1 by its interval.

| statistic | discovery (chr8 + chr21) | confirmation (chr12 + chr17) |
|---|---|---|
| excess-error ratio, pilot model, promoters | 1.086 [1.045, 1.196] | 1.095 [1.046, 1.247] |
| excess-error ratio, pilot model, gene bodies | 1.069 [1.013, 1.291] | 1.103 [1.000, 1.222] |
| excess-error ratio, linear baseline, promoters | 1.193 [1.092, 1.387] | 1.200 [1.042, 1.253] |
| share of excess error in the top 20%, promoters | 0.261 [0.243, 0.283] | 0.251 [0.234, 0.264] |
| relative error difference pilot against linear, all genes, promoters | 0.554 | 0.572 |
| the same, cell-specific genes | 0.669 | 0.661 |
| winner changes, promoters; gene bodies (of 39) | 3; 1 | 3; 0 |
| winner changes when restricted to expressed genes | 0; 0 | 0; 0 |
| Spearman, all-gene against cell-specific-gene comparison, promoters; bodies | 0.944; 0.875 | 0.942; 0.912 |

**Limitations.** The pilot model lost to the linear baseline on 88 of 90 target-by-chromosome sets, so the two predictors are far apart and a winner change is unlikely. Two close models may behave differently.

- **Data**: 39 validation targets in 22 cell types with RNA-seq.
- **Method**: `code/c_resid.py` (discovery: no argument; confirmation: `chr12,chr17`).
- **Outputs**: `numbers.json` keys `resid.ps.all.prom`, `resid.ps.all.body`, and the same under `resid_conf`.

### The signed residual of active marks is weakly negative at cell-specifically expressed genes

The residual is prediction minus truth, so a negative correlation means under-prediction at genes with higher cell-specific expression. With the predicted level removed, the pilot model's residual correlates with cell-specific expression at -0.172 [-0.402, -0.113] at promoters for active marks and accessibility on discovery (14 cell types) and at -0.155 [-0.309, -0.085] on confirmation (p = 0.0012).
For all assay classes together it is -0.138 and -0.098 at promoters. An expression proxy computed from the cell type's training tracks correlates at -0.128 and -0.122 (active marks, promoters). The effect is small.

**Limitations.** This was not a written prediction, and the discovery p-values do not pass the correction for the number of looks.

### Confirmation test

Prediction P7 in `ATTACK.md`: at most 4 winner changes at promoters and at most 4 in bodies; Spearman at least 0.8 for both; pilot excess-error ratio at promoters between 1.0 and 1.25. Result: passed (3; 0; 0.94 and 0.91; 1.095).

## Explanations ruled out

| Boring explanation | Test | Result |
|---|---|---|
| Cell-specific genes have higher signal, and error grows with signal | comparison at equal predicted level | the ratio stays at 1.09 |
| The noise floor is higher at these genes | excess error is error minus the pseudo-replicate noise floor | included |
| The two predictors are too far apart to change order | none | open; see limitations |

## Potential follow-ups

1. **Computation**: repeat the winner-change count on two close miniCANDI recipes from the leaderboard. If the order still holds in 90% of targets, drop the idea of an expression-weighted metric.
2. **Computation**: test a loss weight on promoters of genes with a high cross-cell variance of the track (no RNA-seq needed).

## References

1. Schreiber et al., 2023, Genome Biology, "The ENCODE Imputation Challenge": the metrics of the challenge, including the region-restricted ones.

## Data

- Pilot-model predictions: `/project/compbio-lab/mfa76/gaze4_rna/pred/`. RNA-seq: `downloads.tsv`.
