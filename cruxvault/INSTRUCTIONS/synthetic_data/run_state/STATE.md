# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass a covariate-aware realism QC, with defensible covariate effects and noise (G6, G7, G11). Training CANDI (G14) and sizing the synthetic data by cell type, assay and measurement (G13) come after.

## Horizon
Time horizon: awaiting PI (asked 2026-12-10). First measured result due: awaiting PI.

## In flight
- C10 realism ablation (background builder, branch chunk/t412cfx-C10): five v5 sets each with one component reverted, realism on each; output cruxvault/results/t412_covfx_ablation/. Solar work dir /project/compbio-lab/mfa76/t412/covfx_work/ablation.

## Next
1. Read C10; fix or unwire the component that kills long-range autocorrelation.
2. Design the covariate-aware realism QC (G11) after the PI answers.
3. Add cell-to-cell variation that is not cell-type specific (peak-height spread, domain-level field) so libraries stop copying the Average peak for peak (seen in results/t412_figs).

## Open asks to the PI
Tiers, horizon, realism pass bar, covariate-aware QC design (asked 2026-12-10).
