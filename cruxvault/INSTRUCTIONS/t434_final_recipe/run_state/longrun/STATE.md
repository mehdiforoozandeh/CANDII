# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, ICC (P0) and MOESM4 (P1). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md. Plan: .orchestrate/plan.md (Log holds every verdict and amendment).

## Where
Branch exp/t434-final-recipe (PR 88), head 95620dc3+. Waves 0-2 merged (C0-C4b, C6 probe only, C7-C10, C14). Base trained (6 seeds DONE). Boards built; they reproduce our earlier entries (validation 1/11, MOESM2 11/26, MOESM4 9/26). Measured about 307 CPU-h; projected total about 5,840 (D23).

## In flight (Fir)
- Base ICC scored (results/t434/icc/ICC.md): vs earlier heads, better on count CRPS (imputation), worse on specific variance recovered (0.434 vs 0.504/0.508), ties on the rest.
- Builders running: C15 (validation arms, chunk/t434-C15), C13 (ChromImpute, chunk/t434-C13). Review slips, merge.
- Average metrics 10617037 (cap 65, D26); then rivals/average/runall.sh.
- eDICE CPU store 10616986 (reduced, labelled); then rivals/edice/runall.sh.
- GPU full recipes: Avocado 10546654/55, eDICE 10546656/62 (~17-20 h from 10:45Z); then rivals/gpu/runall.sh.
- Strength retraining DONE (3 runs pulled); scored in C21.

## Next 3
1. Run the follow-up runall.sh of each Fir batch once (no loops).
2. C15 (recipe arms on validation) once validation cores land.
3. Milestone report to the PI when the base ICC scores land.

## Open asks to the PI
- Fork-5 blind strength value (D8): due at wave 5, not yet asked.
