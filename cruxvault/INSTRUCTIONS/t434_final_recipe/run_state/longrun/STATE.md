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

## In flight (2026-12-17)
Fir is UP. Nibi is still DOWN and its blind copy is unreachable and uncancellable.

- Validation board scoring, Fir: SUBMITTED 2026-12-17T10:32Z and queued on Priority.
  11294696 entry (45 tasks), 11294818 progress, 11294829 collect. This is what finally puts
  the frozen recipe on the validation board, and it also answers whether the neighbour-cell
  blend closes either correlation gap. Nothing needed resubmitting.
- Blind entry, Fir: a builder is deriving the three blind run dirs and submitting the arrays.
  It needs NO data move: tools/t399/blind_run_dir.py rebuilds the blind checkpoint from
  runs_t434/base_mm_nd_trainval/seed{0,1,2} plus
  /scratch/mforooz/t434/aux/eic_v1_3_nd_trainval_blind_average.h5, both on Fir.
- Blind entry, Nibi: 30483922, 30484630, 30484632. Unreachable. 67 of 152 done at last read,
  one TIMEOUT (seed 2 task 2, C31M01). When Nibi answers, CLEAR the projection below and
  re-read the real figure, then decide whether to cancel the duplicate.

## Budget
PI ruling 2026-12-17: charge Nibi's unreachable arrays their PROJECTED 1383 CPU-h, not the
3589 they reserve, so the Fir run can start. Needs T434_BUDGET_ALLOW_BLIND=1. Committed 4623.3
of 7000; the blind entry fits at 6006.3. TRAP: committed() charges a non-terminal job
max(used, cap), so a projection under the cap binds only when the row is marked terminal.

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
