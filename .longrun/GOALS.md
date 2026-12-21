# Requirements ledger

One row per requirement in the PI's documents. Tier: P0 the run fails without it, P1 expected, P2 if time allows, P3 do not build.
Status: open, partial, done, dropped (dropped needs a PI decision id in Evidence). Done needs a measured result linked in Evidence.
Provenance: PI doc, PI, agent proposal approved.

| ID | Tier | Requirement (quoted) | Source | Provenance | Status | Evidence |
|---|---|---|---|---|---|---|
| G1 | P0 | "a verified corpus 48 hours after the start; one week is the limit" | BUILD_PLAN.md:14 | PI (ruling 35) | open | |
| G2 | P0 | M: the bigWig mirror, 12,255 files, 3.90 TB, each checked against its listed size | BUILD_PLAN.md s4, s3 | PI doc | open | |
| G3 | P0 | F2: fragment length by ENA streams for the 9,654 ChIP experiments; retry rule; time box at hour 24 | BUILD_PLAN.md s4, s8; VISION s14 (b) | PI (ruling 36) | open | |
| G4 | P0 | E: count the 5,972 ENCODE and EpiATLAS measurements from their BAMs | BUILD_PLAN.md s4 | PI doc | open | |
| G5 | P0 | G: the 225 ChIP-Atlas ATAC-seq and DNase-seq measurements from FASTQ | BUILD_PLAN.md s4; VISION s14 (g) | PI doc | open | |
| G6 | P0 | A: the 300 anchor experiments in both forms, scored by the frozen pass rule | BUILD_PLAN.md s4; VISION s14 (e) | PI doc | open | |
| G7 | P0 | D1: production converter, bit-identical to build_pair.py on the 15 spent pairs | BUILD_PLAN.md s4 | PI doc | done | 15 of 15 pairs bit-identical on 23 of 23 chromosomes (Fir job 11984477); 239-317 s, 9.9-10.0 GB per track; commit c9af1cbd |
| G8 | P0 | D3, F4: QC score per converted track, thresholds frozen before the pilot; failing tracks kept | BUILD_PLAN.md s8; VISION s14 (a); ruling 33 | PI | open | |
| G9 | P0 | C1: the build list and the split redraw by date, both leak joins | BUILD_PLAN.md s4 | PI doc | done | configs/epi4d_build/ (11,159 tracks; split 7,376 / 1,993 / 7,762; CP2 max move -0.15%; 0 leak hits in validation and test), commit e2800add |
| G10 | P0 | CP1b: bit-identical calibration tracks across Fir, Nibi and Solar | BUILD_PLAN.md s2 | PI doc | partial | Fir vs Solar: 230 of 230 arrays identical (Solar job 517407); Nibi not tested |
| G11 | P0 | P and CP3: pilot of about 90 tracks + 10 control pairs; report to the PI at about hour 14; conversion waits for the PI's yes | BUILD_PLAN.md s9; VISION s14 (c), (d); ruling 35 | PI | open | |
| G12 | P0 | F3: convert the 10,935 kept ChIP-Atlas tracks; controls take the d of their ChIP experiment | BUILD_PLAN.md s4 | PI doc | open | |
| G13 | P0 | T, S, CP7: transfer to Fir, store build, verify exits 0; manifest with pipeline, d route, QC, lab, date, strength | BUILD_PLAN.md s4, s7; ruling 32 | PI | open | |
| G14 | P1 | X: the 2 x 2 run-type experiment, after the corpus, inside the week | BUILD_PLAN.md s4; VISION s14 (f); ruling 37 | PI | open | |
| G15 | P1 | N: harmonized cell-state names and final reporting strata, inside the week | BUILD_PLAN.md s4; ruling 37 | PI | open | |
| G16 | P1 | AR: mirror archive on Fir /nearline, verified | BUILD_PLAN.md s4 | PI doc | open | |
| G17 | P0 | corpus on Fir /scratch until /project file slots are free (ruling 40) | Epi4D DECISIONS.md ruling 40 | PI | open | |
