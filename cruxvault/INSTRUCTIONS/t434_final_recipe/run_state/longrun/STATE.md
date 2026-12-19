# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, the imputation-correction-calibration
board (required) and MOESM4 (expected). The PI wants better calibrated, higher quality
predictions FROM THE MODEL; no recipe step fitted on target data (D97).

## Where (2026-12-19, evening)
Branch exp/t434-final-recipe (PR 88, the PI merges). Blind registration HELD by the PI.
Candidate recipe (NOT yet in tools/t434/recipe.py or fusion.py): three-seed mean; run-type tag
cap (30 M reads single-end and mixed ChIP-seq, 60 M tags paired-end, 50 M accessibility);
mean-matched blend with the neighbor-cell ridge at model share 0.25, ridges refitted without the
defective paired-end H3K4me3 library; shrinkage rule OPEN. Genome-wide validation board: 0.2415
(cap + training-fitted shrinkage), 0.2089 (cap, none), rank 1 of 11; best rival 0.2778.
PI plan: read the architecture deck, then an option walk (alacarte) over all remaining choices,
then final EIC results for the paper.
PI entry point: cruxvault/INSTRUCTIONS/miniCANDI/ (README status table; refresh with sync.sh,
commit, rsync to the repo-root checkout). Architecture deck (standing reference, keep updated):
cruxvault/presentations/t434-minicandi-architecture/ (deck agent ad8887c87a079cf90).

## Tests ordered by the PI before finalizing (results in each lead's RESULT.md)
- coarse-scale loss: FINAL, no recipe change. Height-matched, its broad-mark gain is +0.008.
- paired-end fold: FINAL. Both blend forms help correlation; mean-matched is worse in height on
  3 paired-end histone targets of one fold model; blind-target levels lean to mean-matched.
- sequence encoder (staged, max pooling): FINAL, no value (correlation -0.002, noise 0.005).
- height-shift diagnosis: no fault; peak height varies between runs 26% to 47% at equal loss.
  Rule (D136): one-run squared error is read height-matched or with the best slope.
  Control retrain of the unchanged model (128 CPU-h reserved) = PI fork, ASKED, not run.
- cross-cell statistics inputs (agent a40ef6c97078ce09a, Fable): interim on 26 of 43: no value,
  the ridge stays (blend adds +0.05 on top of both variants). Rerun jobs 11805312, 11805315,
  11805348; my wait bi4rqua48; then resume the agent for the final tables.
- hyperparameter search (agent ac65aebcc8d6f555f, Sonnet, no Gemini): round 1 scored (three
  correlation winners, repressive squared error worse). Round 2: r0_3, r2_2, r2_4, r2_5 done;
  r2_1, r2_3, r2_6 TIMEOUT; cap raised 500 to 545 for reruns; agent resumed to collect, amend
  the squared-error guard (D136), rerun, hand back. Then 2 full runs (216 CPU-h held).

## Agents (resume with SendMessage by id)
Fable runs write/run agents (PI standing rule); Sonnet for read-only and for the search.
Opus 5.5 is stopped by its safeguard here. Finished: pe-fold a11febbb2dc11b9a4, coarse-loss
a0b2836a2b0e85785, dna-encoder afb1c91fe5e18cbe5, height-shift a70dee76c819c96bb.
I hold cluster waits (sbatch --wait with afterany, in the background) and resume the agent.

## Budget
PI limit 9000 CPU-h. Main ledger about 5073. Lead caps this period: pe-fold 140, xcell-stats 265,
dna-encoder 180, hpo 545, coarse-loss 231 (lead total 362), height-shift 15.

## Next, in order
1. Relay each result; refresh the miniCANDI folder and the deck (slide 25: blend form,
   paired-end fold, coarse loss, encoder, statistics, search, height variation).
2. Option walk with the PI: shrinkage rule; blend form; control retrain; coarse-loss follow-ups;
   search finalists; the DNase-seq validation item (settle from board files first).
3. Implement the candidate in recipe.py / fusion.py; refit share and shrinkage on capped
   renderings; refit blind ridges on Nibi without the defective library; then blind entry,
   collect, registration update (only when the PI lifts the hold).
4. Owed: GOALS.md upkeep; "superseded" marks on D52, D45, D88, D102; crux tasks and findings
   for lead results; merge lead branches into exp/t434-final-recipe (never main); restamp rows
   from icc/ROW_LABELS.md; verify blend-fix collect job 11651676; the failing recipe-keys test
   also fails on main (name it to the PI).

## Do not
- Do not rebuild the blind tables, eval set or freeze file. Do not run the blind set on Fir.
- Do not clear the ensemble folder. Do not mint a registration; the PI registers.
- Do not score /scratch/mforooz/t434/icc_recipe/ens3_calibrated_nb (D97).
- No track identifiers, task ids, decision codes, cell line short names in text for the PI.

## Open asks to the PI
(i) Control retrain of the unchanged model, yes or no (recommend yes).
(ii) Blend form, at the option walk (recommend mean-matched).
(iii) Shrinkage rule, at the option walk (recommend training-fitted factors).
