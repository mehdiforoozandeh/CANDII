# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
Plan: run_state/PLAN.md (copy of .orchestrate/plan_v6.md; its Log is the run memory). Wave 1 merged into exp/t412-synthetic-data at aaec9cf8 except the noise fit: C14 is on retry 1 (its count-model calibration scored single tracks, but the gate scores per-assay median curves; the old 0.750 is void). Worktree .claude/worktrees/.orchestrate-wt/jolly-agnesi-85fd07/C14.

## Next
1. Review and merge the C14 retry.
2. Wave 2 from the merged branch: C13b, the realism check v2 baseline on v4_small and v5_small with calibration on untouched val tracks; C20, generator v6 wiring (NB noise from C14, library variation from C16 per D28, nuisance bounds from C17).
3. If a calibration is not 'calibrated', run C13r; else wave 3, C21.

## Open asks to the PI
none.
