# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, ICC (P0) and MOESM4 (P1). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md. Plan: .orchestrate/plan.md (Log holds every verdict and amendment).

## Where
Umbrella worktree .claude/worktrees/finalrecipe, branch exp/t434-final-recipe (PR 88), head dd5a60aa. Merged: C0, C1, C2 (retry 1), C3 (retry 1), C6 (partial: probe only), C7.
Base trained: Fir /project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_{trainonly,trainval}/seed{0,1,2}, all DONE. Measured so far about 300 CPU-h (sacct CPUTimeRAW, t434_ jobs).
C6 projection 140 CPU-h > cap 80, so its 43-task array did not run; the first measured result now comes from C8 + C15 on the real base.

## In flight
- C4a board regimes: reviewer running (opus).
- Wave 2 builders (cut at dd5a60aa): C8 validation cores (Fir), C9 ICC of base (Fir), C10 rival adapter + Average (Fir), C14 ICC distribution arms (Fir).
- Longrun audit (first).

## Next 3
1. Merge C4a after review; launch C4b.
2. Review/merge wave-2 slips; one watch per Fir batch.
3. Base-stage milestone report to the PI with projected total (D11).

## Open asks to the PI
none (D15 answered 2026-12-13: 2019 pipeline constants inferred from truth are admissible, pipeline-level only)
