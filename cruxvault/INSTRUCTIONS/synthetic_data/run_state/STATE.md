# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
Nothing running. C13f merged (c855e11e): floor q0.95; real 8-assay pass 0.990; per-assay power 0.625 (was 0.923); rounds 4-6 pass the assay bar 9/9, full gate fails 9/9 on effects only. Waiting on PI via foreman.

## Next
1. Review C13f; merge if the full gate passes real >= 0.90 and v5_small still fails.
2. If a round passes the new bar: training test on pilot chromosomes (D36, D20 share sweep, D6 bar). If none passes: round 7 (round 6 without the DNase field).
3. Version-6 figures (C23).

## Open asks to the PI
(i) Recalibrate the floor by a real-only rule (real 8-assay pass ~0.90) and rescore once? Recommend yes (power fell 0.92 -> 0.63). Changes the floor after one scoring.
(ii) Start the chr21 training test now (0/10/30%, 3 seeds, vs relabelling bar) while effects fail (breaks D3)? Recommend yes, exploratory, with an effects-repair round in parallel.
(iii) Hook: cause found (session-isolation guard on other worktrees); builders now work in the session worktree. No action needed.
