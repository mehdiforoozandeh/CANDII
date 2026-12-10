# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass a covariate-aware realism QC, with defensible covariate effects and noise (G6, G7, G11). Training CANDI (G14) and sizing the synthetic data by cell type, assay and measurement (G13) come after.

## Horizon
Time horizon: open-ended (D10). First measured result: next realism round on the repaired generator.

## In flight
- Planner (Fable) writing .orchestrate/plan_v6.md: realism check version 2, noise fit, library variation, bounded nuisance, generator v6, gap table, relabelling covariate-response test; training only after the gate passes.
- C10 realism ablation (background builder, branch chunk/t412cfx-C10): five v5 sets each with one component reverted, realism on each; output cruxvault/results/t412_covfx_ablation/. Solar work dir /project/compbio-lab/mfa76/t412/covfx_work/ablation.

- Deep research (5 web researchers): fidelity/utility metrics, standards and genomics simulators, mixing synthetic with real, rebalancing condition space, simulator calibration. Notes: cruxvault/INSTRUCTIONS/synthetic_data/research_notes/Synthetic data training practice/; report then reports/ and RESEARCH_synthetic_data_practice.md.

## Next
0. After the research report: alacarte round with the PI on every QC and mixing decision (D12).
1. Read C10; fix or unwire the component that kills long-range autocorrelation.
2. Design the covariate-aware realism QC (G11) after the PI answers.
3. Add cell-to-cell variation that is not cell-type specific (peak-height spread, domain-level field) so libraries stop copying the Average peak for peak (seen in results/t412_figs).

## Open asks to the PI
none (decision record D13-D23 confirmed 2026-12-10).
