# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, the imputation-correction-calibration
board (required) and MOESM4 (expected). Record: cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md.

## Where
Branch exp/t434-final-recipe (PR 88). Waves 0-6 merged. Recipe frozen:
cruxvault/results/t434/recipe/recipe_v1.json (sha256 96a2e3d0...).

All three clusters are up as of 2026-12-17T19:00Z.

## Where the objectives really stand
ZERO of the four are met by the frozen recipe. Validation 1/11, MOESM2 11/26, MOESM4 9/26 are
all OLDER single-seed models. The ICC board 1/9 row says in its own label that it is the base
checkpoint averaged over seeds 0-2, with no ceiling, no shrinkage and no blend. The frozen
recipe is scored on NO board. Both runs below are its first.

## In flight (2026-12-17T19:35Z)
FIR, validation board, retry 1, writing /scratch/mforooz/t434/valboard/entry_v2:
- 11371716 entry, 43 model tasks 0-42, %12, 5 CPUs, 20000M, 0:45:00
- 11371812 entry, 2 Average tasks 43-44, 12 CPUs, 48000M, 2:00:00 (run 1 killed them at 20000M)
- 11371882 progress, 11371927 collect (afterany on both entry arrays)
Run 1 (entry_v1, 11294696) scored 36 of 45 and its collect died. Three defects, all fixed in
6fd8923a, all recorded in D86. entry_v1 is left untouched as the record of run 1. This run
gives the frozen recipe its first board score, and answers whether the cross-cell ridge blend
closes either correlation gap to eDICE.

NIBI, blind cores, 148 of 152 target jobs COMPLETED before Nibi returned. The 4 that timed out
at the 7:20 limit are rerunning at 12:00 with the slow nodes excluded. They RESUME from disk.
- 30585231 seed 0 task 33
- 30585234 seed 2 tasks 2, 30, 50
Output: /scratch/mforooz/t434/cores/base_mm_nd_trainval_blindavg/seed{0,1,2}/blind (197 G).

## Budget
PI limit 7000. Committed 4742.8 after the four submissions above, so 2257 free. The outage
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
