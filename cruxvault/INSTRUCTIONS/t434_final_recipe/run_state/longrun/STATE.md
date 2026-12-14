# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, ICC (P0) and MOESM4 (P1). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md. Plan: .orchestrate/plan.md (Log holds every verdict and amendment).

## Where
Umbrella worktree .claude/worktrees/finalrecipe, branch exp/t434-final-recipe (PR 88), head dd5a60aa. Merged: C0, C1, C2 (retry 1), C3 (retry 1), C6 (partial: probe only), C7.
Base trained: Fir /project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_{trainonly,trainval}/seed{0,1,2}, all DONE. Measured so far about 300 CPU-h (sacct CPUTimeRAW, t434_ jobs).
C6 projection 140 CPU-h > cap 80, so its 43-task array did not run; the first measured result now comes from C8 + C15 on the real base.

## In flight
- Board rows: C4b builder running.
- Wave 2 builders (cut at dd5a60aa): C8 validation cores (Fir), C9 ICC of base (Fir), C10 rival adapter + Average (Fir), C14 ICC distribution arms (Fir).
- Validation-core probes on Fir 10528171, 10528176, 10528277, 10528296: check once at the next event, then run cruxvault/results/t434/valpilot/runall.sh (submits the 3 arrays + means if the projection fits cap 450).

## Next 3
1. Probe check, then valpilot runall.sh; then C15 (recipe on validation) when cores land.
2. Review and merge the wave-2 builder reports; one status check per Fir batch.
3. Base-stage milestone report to the PI with projected total (D11).

## Open asks to the PI
- Fork-5 blind strength value (D8): due at wave 5, not yet asked.
- D15 answered 2026-12-13.
