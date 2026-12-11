# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
Round 2 of generator version 6 (builder running; worktree .orchestrate-wt/jolly-agnesi-85fd07/C24r2, branch chunk/t412cfx-C24r2). Average alone only (D31), two seeds, chr21 only (D32). Fixes: the H3F3A crash in plan_cells; repair A unwires the dedup cap; repair B fixes ChIP excess zeros and high Fano after a code diagnosis (suspect: paired-end doubling applied as 2x one draw).

## Next
1. Review and merge round 2; next round if the gate fails (stop rule: two rounds without gain -> report to PI).
2. Version-6 figures (C23).
3. Raise the realism-check real pass rate from 0.892 to 0.90 (D30).

## Open asks to the PI
none.
