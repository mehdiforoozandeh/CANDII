# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
Plan: run_state/PLAN.md (snapshot of .orchestrate/plan_v6.md; the Log there is the run memory). Wave 1, all background Opus builders, worktrees under .claude/worktrees/.orchestrate-wt/jolly-agnesi-85fd07/<id>, branches chunk/t412cfx-<id>, Solar code dirs code_v6_<id>:
- C13a realism2.py code + calibration logic (laptop)
- C14 NB dispersion-trend fit + count-model reference
- C15 covariate-effect reproduction check + calibration
- C16 between-cell library variation fit (+ null)
- C17 lab/platform/run-type nuisance bounds
- C18 train-vs-blind gap table + allocation
- C19 covariate-response test of the label-only arm + AUGMENTATIONS.md register

## Next
1. Review and merge wave-1 slips; copy plan Log to run_state/PLAN.md.
2. Wave 2: C13b QC v2 baseline run with calibration on untouched val tracks; C20 generator v6 wiring.
3. If calibration fails: C13r repair; else wave 3 C21 rescoring of the five ablation sets.

## Open asks to the PI
none.
