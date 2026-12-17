# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, the imputation-correction-calibration
board (required) and MOESM4 (expected). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md.

## Where
Branch exp/t434-final-recipe (PR 88). Waves 0-6 merged. Recipe frozen:
cruxvault/results/t434/recipe/recipe_v1.json (sha256 96a2e3d0...).

All three clusters are up as of 2026-12-17T19:00Z.

## Where the objectives really stand (2026-12-17T20:25Z)
EIC validation: the frozen recipe scored 2 of 11, its FIRST board score ever. That is a floor.
It scored 43 of 45; the 2 it missed are the round-1 Average baseline fills, which the
organizers' rule counts as worst. They are rerunning at 160 GB and the board recollects after.
MOESM2 (11/26) and MOESM4 (9/26) are still older single-seed models; the blind run below is
the recipe's first entry on both.
The imputation board can NEVER carry the shipped recipe: two of its five steps are undefined
on a board scoring count distributions (D89). Its row will be the recipe's transferable part,
labelled as such, on the PI's ruling.

## In flight (2026-12-17T20:25Z)
FIR:
- 11377631 the 2 Average baseline fills, 40 CPUs, 160000M, 3 h. 11378160 collect, afterany.
- 11380140 the imputation board ceiling on recipe_v1_counts_transferable.json. When it lands,
  submit the metrics stage: `KITID=T434C27b bash slurm/t434/submit_icc_recipe.sh metrics
  cap_recipe_v1_counts_transferable` (60 CPU-h).
- Done: 43 of 45 validation scores in /scratch/mforooz/t434/valboard/entry_v2.

NIBI blind cores: seeds 0 and 1 complete at 102 files each; seed 2 at 101, one task left
(30585234_2). When it finishes, run the mean, blend, entry and collect stages of
slurm/t434/submit_blind.sh. Do NOT start the blind set on Fir: D87.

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
