# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, the imputation-correction-calibration
board (required) and MOESM4 (expected). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md.

## Where
Branch exp/t434-final-recipe (PR 88). Waves 0-6 merged. Recipe frozen:
cruxvault/results/t434/recipe/recipe_v1.json (sha256 96a2e3d0...).

All three clusters are up as of 2026-12-17T19:00Z.

## Where the objectives really stand (2026-12-17T23:20Z)
EIC validation: the frozen recipe scores 2 of 11, now on all 45 validation experiments, with no
unscored fill counting as worst. That is a real score, not a floor. It is first outright on
several experiments and last on the two sparsest.
MOESM2 (11/26) and MOESM4 (9/26) are still older single-seed models; the blind run below is
the recipe's first entry on both.
The imputation board can NEVER carry the shipped recipe: two of its five steps are undefined
on a board scoring count distributions (D89). Its row will be the recipe's transferable part,
labelled as such, on the PI's ruling.

## In flight (2026-12-18T00:15Z)
FIR:
- CEILING SWEEP (D90): 11409451 (probe, task 0) and 11409611 (tasks 1-42, %12), kit T434C28, 5 CPUs,
  1:30. 43 model experiments x 10 ceilings, genome-wide, from the kept fused store
  /scratch/mforooz/t434/valboard/cores_late. Output /scratch/mforooz/t434/capsweep/cap_<c>/scores.
  Ledger cruxvault/results/t434/capsweep/JOBS.tsv. After it:
    KITID=T434C28 bash slurm/t434/submit_capsweep.sh collect
    pull each cap_<c>/board_validation.tsv to cruxvault/results/t434/capsweep/boards/cap_<c>.tsv
    python -m tools.t434.capsweep select --boards <that> --targets cruxvault/results/t434/valboard/targets.tsv --out cruxvault/results/t434/capsweep
    KITID=T434C28 NAME=primary CHOICE=cruxvault/results/t434/capsweep/choice_primary.tsv bash slurm/t434/submit_capsweep.sh compose
- 11409511 imputation board ceiling step (retry under a fresh name; the ens3 store is rebuilt and
  present). After it:
    KITID=T434C27b bash slurm/t434/submit_icc_recipe.sh metrics cap_recipe_v1_counts_transferable

NIBI:
- 30605566 t434_b1_blend (blind mean 30603071 COMPLETED, 102 files). The entry and collect stages
  are HELD on a PI question: score the registered recipe on the blind set now, or wait for the
  ceiling sweep so the blind set is looked at once. Do NOT start the blind set on Fir: D87.

## Budget
PI limit 7000. Committed 4873.8 after the sweep reservation (323 worst case, about 130 expected).

## Next, in order
1. Sweep -> collect -> select by the D90 rule -> compose -> read the composed board position.
2. Imputation board metrics job when the ceiling store lands.
3. Blind entry and collect, per the PI's answer.
4. Still owed: the arm without the ridge on every board (D46); restamp board rows from
   cruxvault/results/t434/icc/ROW_LABELS.md; ledger upkeep (9 rows with no evidence link, GOALS.md stale).

## Do not
- Do not rebuild the blind tables, eval set or freeze file anywhere. Minting a new freeze after
  seeing results is what pre-registration exists to prevent.
- Do not clear the ensemble folder. The averaging step is additive: it reads the chromosomes
  already present, writes only the missing ones, and opens the file in append mode.
- Do not run the blind set on Fir and Nibi at once.

## Open asks to the PI
Blind entry now with the registered recipe, or after the ceiling sweep (asked 2026-12-18).
