# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
C13f (gate bar with effect floor, D36): builder running in chunk/t412cfx-C13f; calibrates the floor on real tracks only (chr21), commits it, then rescores rounds 4-6 QC only. No generator round running.

## Next
1. Review C13f; merge if the full gate passes real >= 0.90 and v5_small still fails.
2. If a round passes the new bar: training test on pilot chromosomes (D36, D20 share sweep, D6 bar). If none passes: round 7 (round 6 without the DNase field).
3. Version-6 figures (C23).

## Open asks to the PI
(ii) A round-5 builder reported a hook blocked Write/Edit in its worktree and wrote files with shell commands instead; round-6 builder told to stop and report instead. Recommend: look into it, report only.
