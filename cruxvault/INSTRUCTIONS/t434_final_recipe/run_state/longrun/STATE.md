# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, the imputation-correction-calibration
board (must-have) and MOESM4 (expected). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md.

## Where
Branch exp/t434-final-recipe (PR 88). Waves 0-6 merged. Recipe frozen:
cruxvault/results/t434/recipe/recipe_v1.json (sha256 96a2e3d0...).

THE HEADLINE CHANGED on 2026-12-15. The board had only ever scored the bare checkpoint, never
the frozen recipe. Against the four rival methods the bare model leads 6 of 10 headline measures,
ties 1, trails 3. Two losses are real, both to eDICE and both correlation-type: specific variance
recovered above noise 0.4336 against 0.5185 (floor 0.0478), specific correlation 0.3671 against
0.4076 (floor 0.0106). The third, the depth-law deviation against ChromImpute's 0.0004, is
degenerate: a rival's correction output IS the depth law by construction. The earlier four-measure
table shown to the PI was incomplete and has been corrected to him.

Budget: 2,584.6 CPU-h measured of 6,000.

## In flight
- Validation board genome-wide (Fir): seed-1 array running, seed 2 and the mean queued.
- Blind entry: cause found and fixed. The defective-rows drop ran in training mode only, so the
  reading dataset kept a truncated row and believed it was the base view. Fix is committed; the
  guard is untouched; 0 blind rows among the 338 summed, re-measured. A kit bump and the probe
  resubmit (48 CPU-h) are with the builder.
- Scoring the frozen recipe on the board, plus the no-ridge arm (PI ruling): with a builder.
- The depth-law measure made reported-only for methods that cannot correct (PI ruling): builder.
- Board rows for our board are stamped but must be restamped once the recipe is scored.

## Do not clear the ensemble folder
The averaging step is additive: it reads the chromosomes already present, writes only the
missing ones, and opens the file in append mode. The pilot copy already there is extended
to genome-wide, not replaced, and the identity attributes match (the request hash and the
seed-0 checkpoint hash are identical in the pilot and in the live core). Clearing it to
'make room' or to 'start clean' would throw away finished work for no reason.

## Next 3
1. Review and merge the three builders, then restamp the board and rerun the strict test.
2. Land the genome-wide validation board and read its headline pair.
3. Blind entry at full scale once the probe passes.

## Open asks to the PI
- None.
