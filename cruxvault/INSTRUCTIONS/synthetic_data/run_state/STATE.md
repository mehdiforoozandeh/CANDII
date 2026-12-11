# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
Two builders running, disjoint files. (1) Round 5 of generator version 6 (worktree C24r5): default = Average alone + library variation on the control only (D34), 3 seeds, chr21 (D32); up to two repairs (ATAC cut thinning, DNase 1 kb values, H3K36me3 mappability slope). (2) Effects-check testability (worktree C13t, D35): effects with no real pairs at their run type become "not testable"; recalibrate; rescore round 4. Round 4 merged: high-weight pass 4 and 2 (floor 2), failing pairs 9 and 17 (floor 8); read length fixed by crop arms. Overnight: foreman session manages; status to it at each result.

## Next
1. Review and merge round 2; next round if the gate fails (stop rule: two rounds without gain -> report to PI).
2. Version-6 figures (C23).
3. Raise the realism-check real pass rate from 0.892 to 0.90 (D30).

## Open asks to the PI
none.
