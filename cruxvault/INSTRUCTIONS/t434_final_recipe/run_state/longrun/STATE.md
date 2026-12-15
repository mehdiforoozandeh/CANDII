# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, the imputation-correction-calibration
board (P0) and MOESM4 (P1). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md.
Plan: .orchestrate/plan.md (its Log holds every verdict and amendment).

## Where
Branch exp/t434-final-recipe (PR 88). Waves 0-4 merged (C0-C16, C18, C19, C21, C22, C23).
Recipe frozen: cruxvault/results/t434/recipe/recipe_v1.json (sha256 96a2e3d0...). Every
validation arm kept the default except late fusion (0.2075 against 0.1967, per-seed delta SD
0.0021), which is in the recipe at weight 0.625.

Budget, read 2026-12-15 13:05Z: 2,380.2 CPU-h measured, 3,375.4 committed of 6,000.

All three rival methods are scored at their published recipes, 41 measurements each, on the
imputation-correction-calibration board. Ours is the mean of 3 seeds with its seed spread:
count CRPS 1.1693 +- 0.0223, scale-corrected 1.1489 +- 0.0152, pooled calibration error
0.0302 +- 0.0104, worst-stratum 0.0885 +- 0.0040. ChromImpute 1.2935 / 1.1824 / 0.0536 /
0.1118. eDICE at 50 epochs 1.3023 / 1.1208 / 0.0953 / 0.1874. Avocado at 60 epochs 1.3895 /
1.2547 / 0.1192 / 0.1889. We lead every measure except the scale-corrected count CRPS, where
eDICE is 0.0281 better; the board's own tie threshold between those two rows is twice our seed
spread, 0.0304, so that counts as a tie and does not block a first-place claim. It sits at 92
per cent of the threshold. No leaderboard row is stamped yet; that is C24's job, and until it
runs the composite rank and the strict first-place test have not been computed.

## In flight
- Validation board genome-wide (Fir): seed-0 core array, then seeds 1-2, the core mean, and
  stage B by rerunning valboard/runall.sh.
- The submission to the blind MOESM2 and MOESM4 boards: both looks registered and pushed; the
  Nibi probe of the first core is running after its missing track table was copied over.
- The fork 5 arm with the per-library enrichment-strength input: its validation verdict is in
  and keeps the default (-0.0064 on the primary, interval [-0.0220, 0.0073], per-seed delta SD
  0.0089). Its second comparison, the assay median against each library's own value, never
  actually ran: registry.load_run builds the model from the checkpoint's own config and ignores
  the run file the builder edited, so both sides predicted in the same mode. Sent back to the
  builder as retry 2. Its calibration shard 10802263 is still running.

## Next 3
1. Run the follow-up runall.sh of each Fir batch once per monitor event, never in a loop:
   valboard, blind1, arms/fork5_strength_scores.
2. Review and merge the fork 5 retry.
3. When the validation board lands, read valboard/VALBOARD.md and report the matched headline
   pair to the PI.

## Open asks to the PI
- None.
