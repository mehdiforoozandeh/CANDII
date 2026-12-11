# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
Three builders in the session worktree (hook allows only it), disjoint files, commit by path:
- C13g: floor quantile by real-only rule (real 8-assay pass ~0.90, D37); rescore r4-6 once.
- C25: exploratory chr21 training test (D38): share 0/0.10/0.30 + relabelling bar, 3 seeds, round-5 priors (D39), ~3-6 GPU-h Solar.
- C24r7: round 7 = round 6 minus DNase field; repair effects (depth, dedup, MAPQ, read length).

## Next
1. Review each slip; rescore round 7 under the D37 floor.
2. Report the training-test verdict (exploratory) to the PI with seed spread.
3. Version-6 figures (C23).

## Open asks to the PI
None.
