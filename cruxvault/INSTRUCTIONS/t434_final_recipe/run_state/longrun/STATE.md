# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, ICC (P0) and MOESM4 (P1). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md. Plan: .orchestrate/plan.md (Log holds every verdict and amendment).

## Where
Branch exp/t434-final-recipe (PR 88), head 95620dc3+. Waves 0-2 merged (C0-C4b, C6 probe only, C7-C10, C14). Base trained (6 seeds DONE). Boards built; they reproduce our earlier entries (validation 1/11, MOESM2 11/26, MOESM4 9/26). Measured about 307 CPU-h; projected total about 5,840 (D23).

## In flight (Fir)
- Validation-core probes 10528171, 10528176, 10528277, 10528296: when done, run cruxvault/results/t434/valpilot/runall.sh (submits 3 arrays + means if projection fits cap 450).
- ICC of base: 24 shards + keep-store metrics 10528668/71/76; rerun cruxvault/results/t434/icc/runall.sh after (~5 h from 08:09Z).
- Average on ICC: store 10528556; then `T434_C10_CAP=55 bash cruxvault/results/t434/rivals/average/runall.sh` submits metrics.
- ICC distribution fit probe 10528612; base arms wait on the seed-0 ICC store.
- Builders: C11 Avocado, C12 eDICE, C19 strength-input retrain.

## Next 3
1. Run the follow-up runall.sh of each Fir batch once (no loops).
2. C15 (recipe arms on validation) once validation cores land.
3. Milestone report to the PI when the base ICC scores land.

## Open asks to the PI
- Fork-5 blind strength value (D8): due at wave 5, not yet asked.
