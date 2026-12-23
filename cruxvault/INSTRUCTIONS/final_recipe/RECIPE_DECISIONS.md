# Final miniCANDI EIC recipe: PI decision record (2026-12-13)

Goal (PI, verbatim): "the goal is finalizing the recipe to score #1 on EIC validation, MOESM2 and MOESM4 (if being #1 of MOESM4 doesn't make sense with our architecture, we can skip that) and ICC board." "we want to keep trying until we get what we want."

Fairness (PI with Max, 2026-12-13): an entry may use each blind experiment's recorded processing metadata. Other rules stand: EIC data only (plus augmentation and synthetic data); choose on validation; the final entry trains on train+val (ruling 21).

Budget: about 6,000 CPU-h, staged (base model first, about 1,650 CPU-h, then the arms). Fir, Nibi and Solar; use Solar when Fir/Nibi queues stall.

Background: Max's sprints 26, 27, 29 (github.com/mlibbrecht/01_2026-10-19_research, projects/03_2026-10-20_epi_imputation/sprints). Our state: t406 close-out (11/26 MOESM2, 9/26 MOESM4; validation board 1/11 with the t390 depth cap).

| # | fork | choice (default first when arms) | status |
|---|---|---|---|
| 1 | blind looks | Follow Max: register each line before its score; dated amendments before each new result; post-hoc results labelled; every look reported | chosen |
| 2 | output head | Max's formula head (measurement model v2) on our U-Net with extended counts (eic_v1_3), trained on train+val, 3 seeds | chosen |
| 3 | MOESM2 render | Max's recipe: render at each blind experiment's recorded processing (paired-end, its tag count, its fragment length, no single-end dedup) | chosen |
| 4 | MOESM4 | arms: (default) render at the corrected processing (single-end, deduplicated, 30 M reads, 50 M DNase-seq), raw; (arm) the same plus the organizers' quantile normalization | arms |
| 5 | height | arms: (default) rho shrink x -> m + rho (x - m), rho = validation correlation of the mark group; (arm) rho x a per-library enrichment-strength request input (retrain) | arms |
| 6 | core cap | arms: (default) Max's ceiling rule refit on our cores (held-out training+validation libraries); (arm) a smooth, cap-free alternative (PI: "more mathematically satisfying ... don't require ... an arbitrary hard cap") | arms |
| 7 | control | arms on validation: (default) mixed control 0.5 predicted + 0.5 class-average training control; (arm) predicted control only | arms |
| 8 | cross-cell | arms: (default) late fusion (ridge blend of neighbor cells) genome-wide at weight 0.625; (arm) eDICE-like cross-cell attention (retrain) | arms |
| 9 | ensemble | 3 seeds, mean core value | chosen |
| 10 | DNase-seq | DNase-seq core trained on undeduplicated reads, bounded by the cap (in fork 2's retrain) | chosen |
| 11 | heterochromatin | Follow Max: no mark-specific fix; rho per mark group covers it | deferred |
| 12 | synthetic data | park for this session; PR 86 stays a draft | chosen |
| 13 | ICC distribution | arms: (default) Max's calibrated distribution; (arm) shrink mu, keep NB size n | arms |
| 14 | boards | two regimes in tools/leaderboard.py: ICC (256-region confirmation set, headline metrics, 2x seed SD noise floor; our ablations + t408; plus eDICE, ChromImpute, Avocado and the Average: imputation fully, correction as "no correction", calibration with a validation-fitted NB dispersion) and EIC (validation, MOESM2, MOESM4 positions among the published entrants) | chosen |
