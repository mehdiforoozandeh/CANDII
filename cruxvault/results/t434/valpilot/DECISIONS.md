# t434 C8 validation cores: builder decisions

All 2026-12-14.

1. Targets: the 43 validation targets of C6 (`targets.tsv` is a copy of `../proxy/targets.tsv`). Options: 43, or 45 with two unscored. Reason: C34M02 and C50M02 have no target row in tables `eic_v1_3`, so `core predict` refuses them.
2. Three probes of task 0 (C02M22) at 8, 4 and 2 CPUs, not one at 8. Options: one probe at 8 CPUs as briefed, or three. Reason: C6's probe of the same target used 3.4 of 8 allocated cores on average (sacct TotalCPU 5091 s over 1513 s elapsed), so the charged cost (elapsed x allocated CPUs) may fall with fewer CPUs. The batch takes the cheapest completed probe. The extra probes cost about 6 CPU-h, and the choice also prices C19 to C23 (over 2,500 CPU-h of cores).
3. Projection rule: the cheapest probe's CPU-h x 43 targets x 3 seeds, with every target priced as the probe (a ChIP-seq target: count and control pass). Reason: 42 of 43 targets are ChIP-seq. The projection must fit 190 minus the probes' measured cost minus 6 CPU-h (2 means, progress checks); else STOP (plan rule 7).
4. Units check against C6's existing direct count prediction (float16), not a new count pass. Options: reuse it, or a new float32 count pass in the probe. Reason: same run, target and request (plan I2); a new pass would double the probe. The float16 storage bounds the measurable relative difference by 4.9e-4. The check renders mu0 = core x T x d / G_BP with the head's own `render_nb`, because C02M22 is single-end deduplicated with a recorded removal depth: there the head's `mu` is the collision render of mu0, not mu0 itself.
5. Mean jobs depend `afterany` on the three arrays, not `afterok`. Reason: `core mean` averages only the tracks finished in every seed, so a failed task does not block the others, and `afterok` would leave the mean pending forever (DependencyNever).
6. `submit_core.sh` supports Fir and Nibi only. Solar has other paths and no kit; it is not ported (the brief allowed Solar only if Fir stalls).
7. Stride 512 bins (the I2 default; 2x overlap of the 1024-bin window). A stride of 1024 would halve the cost but changes the numbers; it is not used.
