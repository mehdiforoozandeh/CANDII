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

## In flight (2026-12-17T23:20Z)
FIR:
- 11404877 rebuild of the three-seed ensemble store at /scratch/mforooz/t434/icc_recipe/ens3,
  4 CPUs, 3 h, 12 CPU-h. The first store was deleted by score.sh on 2026-12-15 with
  ONION_KEEP_PRED_STORE unset, which is why the ceiling job 11380140 failed. The metrics stage
  already sets that flag, so the rebuild survives. When it lands:
    KITID=T434C27b bash slurm/t434/submit_icc_recipe.sh cap cruxvault/results/t434/recipe/recipe_v1_counts_transferable.json
    KITID=T434C27b bash slurm/t434/submit_icc_recipe.sh metrics cap_recipe_v1_counts_transferable
- Done: 45 of 45 validation scores in /scratch/mforooz/t434/valboard/entry_v2, SUMMARY.md at 2 of 11.

NIBI:
- 30603071 t434_b1_mean, PENDING on Priority (not a dead dependency), 2 CPUs, 4 h. All 102 blind
  cores are present for each of seeds 0, 1 and 2. After it: the blend, entry and collect stages
  of slurm/t434/submit_blind.sh. Do NOT start the blind set on Fir: D87.

## Budget
PI limit 7000. Committed 4760.3, so 2240 free. The outage
override is gone: while Nibi was blind the gate charged it 3589 reservations against a real
cost near 1383, and that is why the figure fell when Nibi answered.

## Next, in order
1. Read 11371927 collect when it lands. Report the blend per measure against its seed spread,
   as an effect on correlation-type measures, never as a gap closing.
2. When the 4 Nibi retries finish, run the blind mean, blend, entry and collect stages of
   slurm/t434/submit_blind.sh. Do NOT start the blind set on Fir: D87.
3. Still owed: the arm without the ridge on every board (PI ruling D46), and restamping board
   rows from cruxvault/results/t434/icc/ROW_LABELS.md.
4. Ledger upkeep the audit of 2026-12-17 found: 9 P0/P1 rows carry no evidence link; the
   stopped enrichment-strength arm still reads open though the PI stopped it (D42); GOALS.md
   has not been written since 2026-12-15 while 70 commits landed.

## Do not
- Do not rebuild the blind tables, eval set or freeze file anywhere. Minting a new freeze after
  seeing results is what pre-registration exists to prevent.
- Do not clear the ensemble folder. The averaging step is additive: it reads the chromosomes
  already present, writes only the missing ones, and opens the file in append mode.
- Do not run the blind set on Fir and Nibi at once.

## Open asks to the PI
None.
