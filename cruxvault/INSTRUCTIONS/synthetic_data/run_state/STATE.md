# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
Round 6 of generator version 6 (builder running; worktree C24r6): default = Average alone + library variation on control (D34), 3 seeds, chr21 (D32). Repairs: control library-variation size; DNase enrichment. Round 5 merged: high-weight pass 3/2/4 (spread 2), failing pairs mean 10.3 (spread 4); ATAC fragment pairing and DNase 1 kb values fixed. Effects check (D35) merged: depth passes. Stop rule hit after round 5 (no high-weight gain two rounds running): routed to foreman for the PI.

## Next
1. Review and merge round 6.
2. HOLD after round 6 merges (foreman 2026-12-11): no new round until the PI rules on the gate bar; then a QC chunk if (a).
3. Version-6 figures (C23).

## Open asks to the PI
(i) Gate bar: all 8 high-weight assays must pass, but real sets pass all 8 only ~0.40 (0.892^8). Recommend: bar where real passes 90% (at most 2 of 8 failing) plus an effect-size floor from real-vs-real differences.
(ii) A round-5 builder reported a hook blocked Write/Edit in its worktree and wrote files with shell commands instead; round-6 builder told to stop and report instead.
