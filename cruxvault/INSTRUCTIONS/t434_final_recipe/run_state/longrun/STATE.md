# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, the imputation-correction-calibration board (P0) and MOESM4 (P1). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md. Plan: .orchestrate/plan.md (Log holds every verdict and amendment).

## Where
Branch exp/t434-final-recipe (PR 88), head 8e348969. Waves 0-4 merged (C0-C16, C18, C19, C22, C23). Recipe frozen: cruxvault/results/t434/recipe/recipe_v1.json (sha256 96a2e3d0...). Every validation arm kept the default except late fusion (0.2075 vs 0.1967, per-seed delta SD 0.0021), which is in the recipe at weight 0.625. Measured 1,910.6 CPU-h; projection 4,160.7 of 6,000.

## In flight
- Validation board genome-wide (Fir): seed-0 core array running, seeds 1-2 and the core mean queued; then stage B (fusion, entry, collect) by rerunning valboard/runall.sh.
- Blind entry 1 (MOESM2 + MOESM4): both looks registered and pushed (commits 7a208383, 8e348969); order.py check passes; checkpoints seeds 0-2 copied to Nibi; ridge array Fir 10800186 PENDING. Blocked at the Globus wait.
- Rivals at published recipes (Fir GPU): Avocado 10546654/55, eDICE 10546656/62; store 10719693; then rivals/gpu/runall.sh.
- ChromImpute full 10719699 (cap 90); then rivals/chromimpute/runall.sh.
- Builder running: C21 (strength arm scoring, chunk/t434-C21, cap 500 CPU-h). Review the slip, merge.
- Distribution arm (fork 13): verdict keep, report written.

## Next 3
1. Run the follow-up runall.sh of each Fir batch once per event (no loops): valboard, rivals/gpu, rivals/chromimpute, blind1.
2. Review and merge the C21 slip.
3. When the validation board lands, read valboard/VALBOARD.md and report the matched headline pair to the PI.

## Open asks to the PI
- Start two Globus transfers, Fir -> Nibi, same paths: /scratch/mforooz/t434/aux/eic_v1_3_nd_trainval_blind_average.h5 (9.3 GB) and /scratch/mforooz/t406/F3/avg_control.h5 (12.6 GB). The blind entry is stopped until both land.
