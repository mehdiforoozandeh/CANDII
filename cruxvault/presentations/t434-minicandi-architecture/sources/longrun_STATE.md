# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe on EIC validation, MOESM2, the imputation-correction-calibration board
and MOESM4. The PI wants better calibrated, higher quality predictions FROM THE MODEL; no recipe
step fitted on target data (D97). Main agent is Opus 5; every subagent is Opus 5 (D140).

## Where (2026-12-19, late)
Branch exp/t434-final-recipe (PR 88, the PI merges). Blind registration HELD by the PI.
The PI is AWAY for an extended period. Nothing needing their judgement proceeds.

### The recipe is SETTLED and going into code
Three-seed arithmetic mean; run-type tag cap (30 M reads single-end and mixed ChIP-seq, 60 M tags
paired-end, 50 M accessibility); mean-matched blend with the neighbour-cell ridge at model share
0.25, ridges refitted without the defective paired-end H3K4me3 library; NO SHRINKAGE (D144).
Validation board without shrinkage: 0.20889, rank 1 of 11, best rival 0.28648, board noise 0.005.
Implementation agent a26eeeec3d473d67e is putting it into tools/t434/recipe.py and fusion.py.
Note: the tag cap was never in recipe.py, only in the blend lead's gwboard.py; recipe_v1.json is
stale on three counts (D145).

### The accessibility data bug is now the main event (D148, D151, D153)
The data tables silently dropped 18 of 38 accessibility training experiments and 2 of 3 validation
ones: they exist only as single-end ablation rows and never become targets or training rows.
14 of the 18 are complete on disk (12 on Nibi, 2 on Fir). Recovering them takes the accessibility
training pool from 20 experiments to 34, and within the enzymatic assay from 16 to 30 qualifying
training tracks, for about 30 CPU-h with no alignment and no new reads. The PI ruled: fix the
table AND RETRAIN. Every accessibility result of this run was tuned on a crippled pool.
COUPLING THE PI DOES NOT YET KNOW (D153): their acceptance of the new board definition assumed
accessibility reaches 3 qualifying validation tracks. The recovery reaches 2. Only the never-built
experiment supplies the third cell, and it is dropped from this round on cost. So D146 is
contingent, accessibility stays reported apart, and the two decisions go back to the PI together.

## Running now
- Control retrain of the unchanged model on Fir, 3-job chain, 127.33 CPU-h reserved, reading rule
  fixed in advance and coded so it cannot report a fourth outcome. My wait: brdnyx1lb.
- Hyperparameter search, full-length run: training and resume COMPLETED, scoring still RUNNING.
  My wait: bsx1683ki. Win rule written before any score, in the hpo lead's RESULT.md.
- Data agent ab5dcda65e3c7afbd: first Globus transfer verified on Fir; starting the table rebuild
  and four more tape recalls (17.45 GiB to move, 9.33 GiB of it still on tape across 4 archives).
- Recipe implementation agent a26eeeec3d473d67e.

## Budget, the binding constraint
Limit 9,000. USED 6,611.6 (tools.t434.budget project), about 2,388 left. The ledger sum of 10,917
is every reservation ever written, NOT spend; do not quote it. Measured reservations ahead:
rebuild 30, retrain three seeds 264, genome-wide board at 44 targets about 1,689. Subtotal 1,983,
headroom 405, against the 452 the last board pass spent on retries alone. The never-built
experiment's 2,688 worst case does not fit alongside the retrain under any arrangement.
The genome-wide board is HELD at a gate before submission for exactly this reason.

## Transfer route (D150)
Globus CLI 3.45.0 on Fir at ~/globus_cli_env. The PI authenticated once and consented to both
collections. Mapped collection ids (NOT the endpoint ids): Nibi
07baf15f-d7fd-4b6a-bf8a-5b5ef2e229d3, Fir 8dec4129-9ab4-451d-a45f-5b4b8471f7a3. Sessions expire;
if one asks for consent again, STOP and tell the PI. Never authenticate for them.

## Do not
- Do not merge or push to main; PR 88 is the PI's. No force-push, delete or overwrite unshown.
- Do not run the blind set, rebuild the blind tables or freeze file, or mint a registration.
- Do not score /scratch/mforooz/t434/icc_recipe/ens3_calibrated_nb (D97).
- Do not write to Nibi scratch (over quota: 5,791 GiB of 1,024 GiB) or under /scratch/maxwl/.
  Never delete to make room.
- No task ids, decision codes, job ids, cell line short names or accessions in PI text.

## Waiting for the PI
(i) The never-built accessibility experiment: build it or not, once the merge-step probe gives a
    real cost instead of the 2,688 worst case. It alone makes accessibility enter the headline.
(ii) The genome-wide board: one pass or staged, given 405 of headroom.
(iii) What to do if accessibility stops one validation track short of the headline.
