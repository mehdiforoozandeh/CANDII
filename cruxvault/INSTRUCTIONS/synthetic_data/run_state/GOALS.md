# Requirements ledger

One row per requirement in the PI's documents. Tier: P0 the run fails without it, P1 expected, P2 if time allows, P3 do not build.
Status: open, partial, done, dropped (dropped needs a PI decision id in Evidence). Done needs a measured result linked in Evidence.
Provenance: PI doc, PI, agent proposal approved.

| ID | Tier | Requirement (quoted) | Source | Provenance | Status | Evidence |
|---|---|---|---|---|---|---|
| G1 | P0 | "generating the high quality synthetic data is the first objective"; train CANDI "only then" | pi/direction_2026-12-10.md:3 | PI doc | open | |
| G2 | P0 | "start by modifying the average signal track (per assay-type average of the training set)"; "nothing celltype specific" | pi/idea.md:3,15 | PI doc | done | generator v4/v5 average biology (tools/t412/synthgen.py) |
| G3 | P0 | "does not introduce cell type specific false data into the model but at the same time follows biological average" | pi/direction_2026-12-10.md:7 | PI doc | partial | Average start; library field z is the only per-library shape term |
| G4 | P0 | "for any covariate type that candi accepts as input, we want to be able to simulate that covariate effects" | pi/idea.md:30 | PI doc | partial | 4 of 11 covariates wired (results/t412_covfx/SUMMARY.md) |
| G5 | P0 | "the 'covariate effect introducing function' must be different for different covariates" | pi/direction_2026-12-10.md:17 | PI doc | partial | one function per covariate in tools/t412/covfx/ |
| G6 | P0 | covariate effects "based on real known biological and experimental effects"; "biologically and empirically defensible and correct" | pi/direction_2026-12-10.md:11,19 | PI doc | partial | per-covariate research + real-pair validation (results/t412_covfx/) |
| G7 | P0 | noise introduced "in a biologically defensible way. Biologically and mathematically defensible" | pi/direction_2026-12-10.md:11 | PI doc | open | NB sampling, dedup cap; not yet justified per term |
| G8 | P0 | each covariate transform validated on real data, "better than random" | pi/redirect_2026-12-10.md (orchestrate request) | PI doc | partial | 4 pass, 3 fail (results/t412_covfx/SUMMARY.md) |
| G9 | P0 | compare "track's cdf and other aggregate profiles with the real data" | pi/redirect_2026-12-10.md | PI doc | partial | tools/t412/realism.py checks 1-2 |
| G10 | P0 | synthetic-vs-real correlation "in the healthy range of what real tracks' correlations with each other" | pi/redirect_2026-12-10.md | PI doc | partial | realism.py check 3 |
| G11 | P0 | "a better and more versatile realism check": a covariate change that legitimately moves the CDF must not fail QC | pi/direction_2026-12-10.md:17 | PI doc | open | |
| G12 | P0 | "iterate until we have a generator that can give us high quality synthetic data that pass the realism test" | pi/direction_2026-12-10.md (earlier rulings) | PI | open | v4 8/27, v5 3/27 assays pass (results/t412_covfx/realism/REALISM.md) |
| G13 | P1 | decide "how much synthetic data", "for which assays and celltypes? for which measurements" to fill gaps on the cell type, assay and measurement axes and amend the train/test imbalance | pi/direction_2026-12-10.md:5,9 | PI doc | open | |
| G14 | P1 | then train CANDI on the enriched set and test whether it predicts the blind data better (fast-loop proxy; never score the blind board) | pi/direction_2026-12-10.md:5 | PI doc | partial | v4/v5 at share 0.1 lost to label-only (results/t412_v5_fastloop/RESULT.md) |
| G15 | P1 | "identify the speed and throughput bottlenecks" and make the feedback loop "faster, and more informative" | pi/redirect_2026-12-10.md | PI doc | partial | INSTRUCTIONS/synthetic_data/FAST_LOOP.md |
| G16 | P1 | visual inspection figures: Average, synthetic variants per covariate, and the realism checks for the same tracks | pi/redirect_2026-12-10.md (visual request) | PI doc | partial | results/t412_figs (no dedup-off, MAPQ-0 or depth-arm views yet) |
| G17 | P0 | all instructions, history, goals, decisions stored in cruxvault/INSTRUCTIONS/synthetic_data and survive compaction | pi/direction_2026-12-10.md:21 | PI doc | partial | this folder; .longrun -> run_state/ |
| G18 | P0 | EIC-fair data only; no external experiments, biosamples or donors | pi/direction (earlier rulings) | PI | done | generator uses EIC training Average only |
