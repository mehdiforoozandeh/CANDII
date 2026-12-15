# Requirements ledger (t434 final EIC recipe)

Source: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md (RD) and the PI's chat of 2026-12-13. Tiers set by the agent, PI may correct (DECISIONS D2).

| id | requirement (verbatim or RD fork) | source | tier | status | evidence |
|---|---|---|---|---|---|
| G1 | "#1 on EIC validation" | chat | P0 | open | t390 depth cap 1/11 (old model) |
| G2 | "#1 on ... MOESM2" | chat | P0 | open | today 11/26 (t406 truthmatched) |
| G3 | "#1 on ... MOESM4 (if ... doesn't make sense with our architecture, we can skip that)" | chat | P1 | open | today 9/26 |
| G4 | "#1 on ... ICC board" | chat | P0 | open | |
| G5 | "finalizing the recipe" (one frozen recipe, documented) | chat | P0 | open | [RECIPE.md](cruxvault/results/t434/recipe/RECIPE.md) |
| G6 | fork 1: register each line before its score; amendments; disclose every look; post-hoc results labelled | RD 1 | P0 | open | [PREREG.md](cruxvault/results/t434/prereg/PREREG.md) |
| G7 | fork 2: Max's formula head, our U-Net, extended counts, train+val, 3 seeds | RD 2, 9 | P0 | open | [BASE.md](cruxvault/results/t434/base/BASE.md) |
| G8 | fork 3: render at each blind experiment's recorded processing | RD 3 | P0 | open | |
| G9 | fork 4 default: MOESM4 at corrected processing, raw | RD 4 | P1 | open | [FORK4.md](cruxvault/results/t434/arms/fork4/FORK4.md) |
| G10 | fork 4 arm: MOESM4 + organizers' QN | RD 4 | P1 | open | [FORK4.md](cruxvault/results/t434/arms/fork4/FORK4.md) |
| G11 | fork 5 default: rho shrink | RD 5 | P0 | open | [FORK5.md](cruxvault/results/t434/arms/fork5/FORK5.md) |
| G12 | fork 5 arm: per-library enrichment-strength input (retrain) | RD 5 | P1 | open | |
| G13 | fork 6 default: Max's ceiling rule refit on our cores | RD 6 | P0 | open | [FORK6.md](cruxvault/results/t434/arms/fork6/FORK6.md) |
| G14 | fork 6 arm: smooth, cap-free alternative | RD 6 | P1 | open | [FORK6S.md](cruxvault/results/t434/arms/fork6_smooth/FORK6S.md) |
| G15 | fork 7: mixed vs predicted control, chosen on validation | RD 7 | P1 | open | [FORK7.md](cruxvault/results/t434/arms/fork7/FORK7.md) |
| G16 | fork 8 default: late fusion genome-wide, weight 0.625 | RD 8 | P1 | open | [FORK8.md](cruxvault/results/t434/arms/fork8/FORK8.md) |
| G17 | fork 8 arm: eDICE-like cross-cell attention (retrain) | RD 8 | P2 | open | |
| G18 | fork 10: undeduplicated DNase-seq core, capped | RD 10 | P1 | open | |
| G19 | fork 13: ICC distribution arms (Max's calibrated dist default; shrink mu keep n) | RD 13 | P0 | open | [ICC_DIST.md](cruxvault/results/t434/arms/fork13/ICC_DIST.md) |
| G20 | fork 14: ICC regime in tools/leaderboard.py, ablations + t408 + eDICE, ChromImpute, Avocado, Average; 2x seed SD noise floor; each rival covers imputation fully, correction as "no correction", and calibration with a validation-fitted NB dispersion | RD 14 | P0 | open | |
| G21 | fork 14: EIC regime (validation, MOESM2, MOESM4 positions) | RD 14 | P0 | open | |
| G22 | constraint: EIC data only; choose on validation; blind metadata allowed | RD | P0 | in force | |
| G23 | constraint: about 6,000 CPU-h staged; Solar when queues stall | RD | P0 | in force | |
| G24 | fork 11 heterochromatin fix | RD 11 | P3 | deferred | |
| G25 | fork 12 synthetic data | RD 12 | P3 | parked | |
