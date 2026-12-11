# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
Round 3 of generator version 6 (builder running; worktree .orchestrate-wt/jolly-agnesi-85fd07/C24r3). Average alone (D31), chr21 (D32), seeds 1 and 6. Round 2 merged: count model 7/8 high-weight (was 1/8), failing pairs 31 -> 21; gate fail (1 and 0 high-weight pass, seed floor 1). Round 3 suspects: GC/mappability effect applied on top of an Average that already carries it; DNase and control long-range structure.

## Next
1. Review and merge round 2; next round if the gate fails (stop rule: two rounds without gain -> report to PI).
2. Version-6 figures (C23).
3. Raise the realism-check real pass rate from 0.892 to 0.90 (D30).

## Open asks to the PI
none.
