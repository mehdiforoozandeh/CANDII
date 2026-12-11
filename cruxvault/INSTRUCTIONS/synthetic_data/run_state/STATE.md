# State

Rewritten, never appended. Cap: 5 KB.

## Goal now
G1/G12: a generator whose synthetic tracks pass the rebuilt covariate-aware realism QC (QC v2) on all 8 assays with >= 10 training cells, with defensible noise and covariate effects (G6, G7, G11). Training (G14) and sizing (G13) come after the gate passes (D3, D15).

## Horizon
Open-ended (D10). First measured result: QC v2 calibration and baseline on v4_small/v5_small (chunk C13b, wave 2).

## In flight
Nothing running. HOLD (foreman 2026-12-11): no new round, training or genome-wide work until the PI rules on the gate bar. Round 6 merged: high-weight pass 3/2/3, failing pairs 17/18/14 (round 5: 11/12/8, spread 4). H3K4me1 fitted field fixed its failures; DNase fitted field added failures. Effects scorer back on v1 (v2 too lax by its own band; D35 suspended).

## Next
1. After the PI rules: round 7 default = round 6 without the DNase field (keep the H3K4me1 field); a QC chunk for the gate bar if option (a).
2. Recalibrate the effects check change (D35) inside its band, or drop it.
3. Version-6 figures (C23).

## Open asks to the PI
(i) Gate bar: all 8 high-weight assays must pass, but real sets pass all 8 only ~0.40 (0.892^8). Recommend: bar where real passes 90% (at most 2 of 8 failing) plus an effect-size floor from real-vs-real differences.
(ii) A round-5 builder reported a hook blocked Write/Edit in its worktree and wrote files with shell commands instead; round-6 builder told to stop and report instead.
