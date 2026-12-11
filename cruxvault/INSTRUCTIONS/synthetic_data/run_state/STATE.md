# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
Plan: run_state/PLAN.md (copy of .orchestrate/plan_v6.md; its Log is the run memory). Waves 1 and 2 merged into exp/t412-synthetic-data (827f0000): noise fit, effects check, library variation, nuisance bounds, gap table, label-only test, QC v2 code, generator v6 (with the PE fix and D29). QC v2 per-track rule failed calibration twice (0.603 held-out real pass). PI ruling D30: compare per measurement the synthetic set with the real set; real must pass at 90%. Chunk C13s builds that set-level rule; worktree .claude/worktrees/.orchestrate-wt/jolly-agnesi-85fd07/C13s.

## Next
1. Review and merge C13s. If not calibrated, repair again (D30: keep working until real passes 90%).
2. Wave 3, C21: rescore the five ablation sets with the calibrated check.
3. Wave 4, C22: generator v6 round 1, library variation vs the Average alone (D28), both with NB noise.

## Open asks to the PI
none.
