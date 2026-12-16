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

## In flight — BOTH CLUSTERS ARE OUT (2026-12-16)
Fir and Nibi are both unreachable. Nothing can be submitted anywhere, and that is correct rather
than a defect: every submitter runs `budget gate --add`, the gate reads job records on both
clusters, and it refuses instead of treating an unreadable cluster as zero spend. Do NOT bypass
the gate or feed it a stale figure.

- Blind entry, Nibi, all three seeds: 30483922 (seed 0, tasks 1-50), 30484630 and 30484632
  (seeds 1 and 2, tasks 0-50). Last reading before the outage: 67 of 152 done, 0 failed, plus
  ONE TIMEOUT to resubmit, seed 2 task 2, target C31M01, 26425 s against a 26400 s limit. It
  resumes from what is on disk, so it needs a resubmit with a longer limit, not a rerun. Not
  systemic: of 67 finished tasks the slowest took 20474 s and none came within 20 percent.
- Validation board, Fir: COMPLETE. Cores for all three seeds, the core mean, and the ridge
  (85.0 CPU-h measured against 323 reserved, 43 of 43 tasks). 43 fused cores exist at
  /scratch/mforooz/t434/valboard/cores_late/base_mm_nd_trainonly/ens_arithmetic/val/.
- NOT yet done: scoring the fused cores against the unfused ones. That is the next submission.
  WARNING: `submit_valboard.sh board` will DIE, not skip, because t434_vb_fusion is already in
  its ledger. Use a submitter for the entry and collect stages only.

## Budget while blind
Committed is at most 6582.5 of 7000, so at least 417.5 is free. Arithmetic: 6497.5 before the
ridge, plus its 324 reservation, less that reservation, plus its 85.0 measured. Blind jobs
finishing under their reservations only lower committed further.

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
