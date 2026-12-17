# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, the imputation-correction-calibration
board (must-have) and MOESM4 (expected). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md.

## Where
Branch exp/t434-final-recipe (PR 88). Waves 0-6 merged. Recipe frozen:
cruxvault/results/t434/recipe/recipe_v1.json (sha256 96a2e3d0...).

THE HEADLINE, as it stands 2026-12-16. Against the four rival methods the bare model leads 6 of
10 headline measures, ties 1, trails 3. Two losses are real, both to eDICE and both
correlation-type. The third, the depth-law deviation, is degenerate and is now reported-only for
methods that cannot correct.

THE ENSEMBLE DOES NOT CLOSE THOSE TWO GAPS (measured 2026-12-15, 33.3 CPU-h):
specific variance recovered above noise 0.4336 -> 0.4630, change +0.0294 against a floor of
0.0478, so within noise; gap to eDICE narrows -0.0849 -> -0.0555. Specific correlation
0.3671 -> 0.3772, +0.0100 against a floor of 0.0106; gap narrows -0.0404 -> -0.0304. It DOES
help correction: gap closed against depth-only +0.1838 against a floor of 0.1148.
Score file: cruxvault/results/t434/icc/scores/recipe_ens3_trainonly.json.
So the neighbour-cell blend, which needs the validation board's ridge, is the ONLY remaining
recipe step that could close the two correlation gaps.

## Budget
PI raised the limit 6000 -> 7000 on 2026-12-15. Caps sum 6753 of 7000 after releasing 247 held
for the stopped fork-5 arm. NO FURTHER APPROVAL IS EXPECTED TO BE NEEDED: the blind entry was
reserved at 3344 worst case but measures 9.10 CPU-h a target over 10 finished tasks (range 7.10
to 12.48), which projects about 1383 for the 152 remaining target-jobs. That releases roughly
1960 of reservation as the arrays finish, leaving ample room for the validation board's
remaining blend and no-ridge work, about 580.

## In flight (2026-12-17) — WAITING FOR NIBI, on the PI's ruling
- Validation board scoring, Fir: 11294696 entry (45 tasks), 11294818 progress, 11294829
  collect. Submitted 2026-12-17T10:32Z, queued on Priority. This is the FIRST board score the
  frozen recipe will ever have, and it also answers whether the cross-cell ridge blend closes
  either correlation gap to eDICE.
- Blind-set predictions: BLOCKED, waiting for Nibi. Not for data or compute.
- Nibi arrays 30483922, 30484630, 30484632: unreachable. 67 of 152 done at last read, one
  TIMEOUT (seed 2 task 2, C31M01). They keep running without us.

## WHEN NIBI ANSWERS, do these in order
1. Re-read the budget at once: `T434_BUDGET_ALLOW_BLIND=1` is then WRONG. Drop it and read the
   real figure. While blind the gate charges nibi its full 3589 reservations; the true cost
   projects near 1383, so expect roughly 1200 CPU-h to come back.
2. Copy these FOUR small files to Fir. They are the only thing blocking a Fir run, and the
   three blind run dirs are already built and verified there:
     /scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M
     /scratch/mforooz/t399/blind/eval_tv_cap50M/evalset_blind.json
     /scratch/mforooz/t399/blind/eval_tv_cap50M/FREEZE.md
     /scratch/mforooz/t434/gate   (both look stamps)
   Do NOT rebuild them on Fir. They define the frozen protocol, and minting a new freeze after
   seeing results is what pre-registration exists to prevent (D84).
3. Decide with the PI whether to let the Nibi arrays finish or run on Fir. Do not run both.
4. Resubmit the timed-out task with a longer limit. It RESUMES from disk; do not rerun it.

## Where the objectives really stand
ZERO of the four are met by the frozen recipe. Validation 1/11, MOESM2 11/26, MOESM4 9/26 are
all OLDER single-seed models. The imputation board 1/9 row says in its own label that it is the
base checkpoint averaged over seeds 0-2, with no ceiling, no shrinkage and no blend. The
frozen recipe is scored on NO board. The queued Fir run above is its first.

## Do not clear the ensemble folder
The averaging step is additive: it reads the chromosomes already present, writes only the
missing ones, and opens the file in append mode. The pilot copy already there is extended to
genome-wide, not replaced, and the identity attributes match. Clearing it to 'start clean'
would throw away finished work.

## Next 3
1. When the blind arrays finish, build the three-seed core mean, then render and score the
   blind entry. Do NOT run runall.sh while the arrays are live.
2. Land the genome-wide validation board, then run the blend arm and read whether it closes
   the two correlation gaps. That is the session's remaining scientific question.
3. Restamp the board rows once the recipe is scored; then the challenge rows.

## Open asks to the PI
- None.
