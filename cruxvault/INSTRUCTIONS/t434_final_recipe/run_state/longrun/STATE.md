# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe on EIC validation, MOESM2, the imputation-correction-calibration board
and MOESM4. Better calibrated, higher quality predictions FROM THE MODEL; no recipe step fitted
on target data (D97). Main agent and every subagent are Opus 5 (D140).

## Where (2026-12-20)
Branch exp/t434-final-recipe (PR 88, the PI merges). Blind registration HELD by the PI.

### The recipe is SETTLED and IN CODE (e6a393ae, 824fa839)
Three-seed arithmetic mean; run-type tag cap (30 M reads single-end and mixed ChIP-seq, 60 M tags
paired-end, 50 M accessibility); mean-matched blend with the neighbour-cell ridge at model share
0.25; NO SHRINKAGE (D144). recipe_v2.json sha256 ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f,
its `fits` map EMPTY, so D97 holds by construction. Validation board without shrinkage: 0.20889,
rank 1 of 11, best rival 0.28648, board noise 0.005. Deck at 30 slides, rebuilt and verified.

### TRAINING IS DETERMINISTIC AT A FIXED SEED (D162, archived in LOG.md)
The control retrain reproduced the stored seed 0 checkpoint BYTE-IDENTICALLY (md5
bf0a08290e10e916ca760afd4ad13a74) after 7 h from scratch on a different node with a different kit.
So there is no run-to-run height drift; the arms' height shifts are real effects OF THE ARMS.
PI narrowed the height-matching rule to ACROSS-SEED comparisons only (D163). Coarse-scale loss
reopened on stored runs: broad-active gain restored to +0.0192 / +0.0233 / +0.0218 at 25 bp / 1 kb
/ 5 kb (13 experiments, paired SE 0.005 to 0.007), larger than the baseline's whole across-seed
spread of 0.0148; sharp-mark squared error worse by +34% to +46% and now REAL, not an artefact.
Board tied either way, 0.279 against 0.280. VERDICT UNCHANGED: no recipe change, now on a measured
trade. The swap analysis was a mediation analysis, not confounder control: the broad gain is ~40%
rank ordering and ~60% peak height, both the term's doing.

### Hyperparameter search full run: TIE, NOT ADOPTED (D164, archived)
0.55184 against a base mean of 0.52946, a gain of 1.0730 seed noise against a pre-written threshold
of 2. Gained in all four mark groups, passed both guards everywhere. The metric's noise is dominated
by accessibility: ONE validation experiment carrying a quarter of the score with a seed SD of 0.1054,
five times the next largest, which is why the noise is 0.0209 and not 0.0027. DECIDED: the retrain
runs the UNCHANGED configuration, so any movement is attributable to the recovered data alone.

### The accessibility data bug (D148, D153)
The tables dropped 18 of 38 accessibility training experiments and 2 of 3 validation ones; 112 of
the 148 rows recorded "not built" are complete on disk. 14 training experiments recovered, taking
the pool from 20 to 34 (enzymatic assay 16 to 30 qualifying training tracks against a threshold of 5).
20.58 GB moved Nibi to Fir by Globus, 0 faults, verified in place. PI ruled: fix the tables AND
RETRAIN. CONTINGENCY THE PI NOW KNOWS: the recovery reaches 2 of the 3 qualifying validation tracks
the entry rule needs, so the new board definition does not take effect and accessibility stays
reported apart. Only the never-built experiment supplies the third cell.

## Running now
- Fir 11957700 corrected table build RUNNING (16 CPU-h); 11958036 portal staging of the probe's
  reads PENDING (6 CPU-h). My wait: b4l1dn839. The earlier dry run failed because OUR chain omitted
  fill_covariates.py, not because a row changed (D165).
- Data agent ab5dcda65e3c7afbd (rebuild, probe), deck agent af3f1b53e2a334218 (coarse-loss
  corrections), coarse-loss agent a676f1c4683f4b03b (write-up and rule amendments).

## Budget, the binding constraint
Limit 9,000. USED 6,740.0 (tools.t434.budget project), about 2,238 left after the two live jobs.
The ledger sum is reservations, NOT spend; never quote it. Ahead: retrain three seeds 264,
genome-wide board at 45 targets about 1,689, headroom then ~285 against the 452 the last board pass
spent on retries alone. THE GENOME-WIDE BOARD IS HELD BEFORE SUBMISSION. Adding ONE validation
target later costs about 46, but only because it changes no target's inputs (D156, archived).

## Tape archives (D166, archived)
Intact, not damaged: 14 of 23 are migrated to tape with blocks=1 on disk. A direct extraction of an
offline one burns hours and fails with a read error that looks like data loss. Check the block count
first; it triggers no recall.

## Do not
- Do not merge or push to main; PR 88 is the PI's. No force-push, delete or overwrite unshown.
- Do not run the blind set, rebuild the blind tables or freeze file, or mint a registration.
- Do not score /scratch/mforooz/t434/icc_recipe/ens3_calibrated_nb (D97).
- Do not write to Nibi scratch (over quota) or under /scratch/maxwl/. Never delete to make room.
- No task id, decision code, job id, cell line name or accession in PI-facing text. No crux terms.

## Waiting on the PI
1. Whether to build the never-built accessibility experiment, once the probe gives a real cost
   against the 2,688 CPU-h worst case. It alone puts accessibility into the headline.
2. Whether the genome-wide board runs in one pass or staged. My recommendation: staged.
3. What to say if accessibility stays one validation track short. My recommendation: report it
   apart AND state the data bug plainly in the paper.
